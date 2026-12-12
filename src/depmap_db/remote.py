"""Read depmap tables through an attached catalog such as the lab Quack service.

Every query helper that takes ``db_path`` also accepts a :class:`Remote`::

    import duckdb
    from depmap_db import Remote, scan_models

    con = duckdb.connect()
    con.sql("ATTACH 'quack:ls902663.tail27bcd0.ts.net:9443' AS lab")
    models = scan_models(db_path=Remote(con, "lab.depmap.main")).collect()

Two Quack constraints shape this module. A multi-table query (join, union,
subquery) is only pushed down to the server when every table is referenced by
its qualified name; through ``search_path`` it fails with "Multiple streaming
scans". And Quack forwards only the SQL text, not bound parameters, so
parameter values are rendered into the SQL as escaped DuckDB literals.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import duckdb


@dataclass(frozen=True)
class Remote:
    """An open connection plus the qualified schema holding the depmap tables.

    The connection is borrowed: nothing in depmap_db closes it.

    Attributes:
        con: Open DuckDB connection, e.g. one that has ATTACHed the lab
            Quack service.
        schema: Qualified schema of the depmap tables.
    """

    con: duckdb.DuckDBPyConnection
    schema: str = "lab.depmap.main"


DbSource = str | Path | Remote | None
"""A local database path, a :class:`Remote`, or ``None`` for the configured path."""


def inline_parameters(sql: str, parameters: list[Any]) -> str:
    """Render ``?`` placeholders as escaped DuckDB literals.

    Args:
        sql: Query whose only ``?`` characters are parameter placeholders.
        parameters: Values for the placeholders, in order.

    Returns:
        The SQL with each placeholder replaced by its value as a literal.

    Raises:
        ValueError: If the number of placeholders and values differ.
    """
    pieces = sql.split("?")
    if len(pieces) != len(parameters) + 1:
        raise ValueError(
            f"{len(pieces) - 1} placeholders but {len(parameters)} parameters"
        )
    literals = [str(duckdb.ConstantExpression(value)) for value in parameters]
    return pieces[0] + "".join(
        literal + rest
        for literal, rest in zip(literals, pieces[1:], strict=True)
    )
