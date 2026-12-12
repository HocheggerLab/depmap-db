"""Tests for reading depmap tables through a :class:`Remote` source."""

import os
from collections.abc import Generator
from pathlib import Path

import duckdb
import polars as pl
import pytest

os.environ.setdefault("LOG_LEVEL", "INFO")
os.environ.setdefault("LOG_FILE_PATH", "logs/app.log")

from depmap_db import DatabaseManager, Remote, scan_dataset, scan_table
from depmap_db.config import reload_settings
from depmap_db.database import create_tables, get_db_manager, reset_db_manager
from depmap_db.plots._helpers import extract_gene_values
from depmap_db.polars import table_columns
from depmap_db.query import GeneQueryService
from depmap_db.remote import inline_parameters


@pytest.fixture()
def db_file(tmp_path: Path) -> Generator[Path]:
    """A small depmap database: two models with a TP53 dependency."""
    db_path = tmp_path / "depmap.duckdb"
    settings = reload_settings()
    settings.database.path = db_path
    settings.database.memory = False
    reset_db_manager()
    create_tables()
    db = get_db_manager()
    db.execute('ALTER TABLE gene_effects_wide ADD COLUMN "TP53 (7157)" DOUBLE')
    db.execute_many(
        "INSERT INTO models (model_id, cell_line_name, oncotree_lineage,"
        " oncotree_primary_disease) VALUES (?, ?, ?, ?)",
        [
            ("ACH-1", "O'Cell", "Breast", "Breast Cancer"),
            ("ACH-2", "CellB", "Lung", "Lung Cancer"),
        ],
    )
    db.execute_many(
        'INSERT INTO gene_effects_wide (model_id, "TP53 (7157)") VALUES (?, ?)',
        [("ACH-1", -1.5), ("ACH-2", 0.2)],
    )
    reset_db_manager()
    yield db_path
    reset_db_manager()


@pytest.fixture()
def remote(db_file: Path) -> Generator[Remote]:
    """The same database ATTACHed under a catalog, as over Quack."""
    con = duckdb.connect()
    con.execute(f"ATTACH '{db_file}' AS lab (READ_ONLY)")
    yield Remote(con, "lab.main")
    con.close()


def _same(a: pl.LazyFrame, b: pl.LazyFrame) -> None:
    left, right = a.collect(), b.collect()
    assert left.sort(left.columns).equals(right.sort(right.columns))


def test_scans_agree(db_file: Path, remote: Remote) -> None:
    """Tables, column lists and datasets match between path and Remote."""
    _same(
        scan_table("models", db_path=db_file),
        scan_table("models", db_path=remote),
    )
    assert table_columns(
        "gene_effects_wide", db_path=db_file
    ) == table_columns("gene_effects_wide", db_path=remote)
    _same(
        scan_dataset("mutation_events", db_path=db_file),
        scan_dataset("mutation_events", db_path=remote),
    )


def test_extract_gene_values_reads_two_columns(remote: Remote) -> None:
    """A single gene is read as model_id plus that gene's column."""
    values = extract_gene_values(
        "dependency", "TP53", db_path=remote
    ).collect()
    assert values.columns == ["model_id", "TP53"]
    assert dict(values.iter_rows()) == {"ACH-1": -1.5, "ACH-2": 0.2}


def test_query_service_with_parameters(db_file: Path, remote: Remote) -> None:
    """Parameterised queries give the same rows locally and remotely."""
    results = []
    for manager in (
        DatabaseManager.for_source(db_file),
        DatabaseManager.for_source(remote),
    ):
        service = GeneQueryService(manager)
        models = service.get_dependency_models("tp53 (7157)", lineage="breast")
        results.append(models[["model_id", "dependency"]].to_dict("records"))
        manager.disconnect()
    assert (
        results[0] == results[1] == [{"model_id": "ACH-1", "dependency": -1.5}]
    )


def test_remote_manager_borrows_connection(remote: Remote) -> None:
    """A remote manager qualifies names and never closes the connection."""
    with DatabaseManager.for_source(remote) as manager:
        assert manager.table("models") == "lab.main.models"
        assert manager.table_exists("models")
        assert not manager.table_exists("no_such_table")
    assert remote.con.execute("SELECT 1").fetchall() == [(1,)]


def test_inline_parameters_escapes_quotes() -> None:
    """Quotes in values are escaped, so a value cannot end the literal."""
    sql = inline_parameters("SELECT ? AS a, ? AS n", ["O'Cell", 3])
    assert sql == "SELECT 'O''Cell' AS a, 3 AS n"
    assert duckdb.sql(sql).fetchall() == [("O'Cell", 3)]


def test_inline_parameters_count_mismatch() -> None:
    """A placeholder/value count mismatch raises instead of shifting values."""
    with pytest.raises(ValueError, match="placeholders"):
        inline_parameters("SELECT ?, ?", ["a"])
