"""Command line interface for the DepMap database application."""

import functools
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import click
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from depmap_db.duckdb_compat import fetch_one, fetch_row

from .config import get_logger, get_settings, reload_settings
from .database import create_tables, get_current_schema_version, get_db_manager
from .database.connection import reset_db_manager
from .database.queries import get_available_views
from .database.schema import Schema
from .downloader import FileManager, RefreshPlanner, ReleaseTracker
from .etl.processors import (
    GeneEffectWideProcessor,
    GeneExpressionWideProcessor,
    GeneProcessor,
    ModelProcessor,
    MutationsProcessor,
    PrismMTS028Processor,
    PrismPrimaryWideProcessor,
    PrismSecondaryProcessor,
    ProteinExpressionMSWideProcessor,
)
from .etl.processors.base import BaseProcessor
from .polars import (
    SUPPORTED_POLARS_DATASETS,
    SUPPORTED_POLARS_TABLES,
    export_polars_datasets,
    export_polars_tables,
)
from .query import (
    GeneQueryService,
    MutationClass,
    MutationQueryService,
    ProteinQueryService,
    QueryFormat,
    SummaryGrouping,
)
from .utils.constants import (
    DEPMAP_FILES,
    PHASE_1_DATASETS,
    SUPPORTED_DATASETS,
)

logger = get_logger(__name__)
console = Console()


def _get_processor(dataset_name: str) -> BaseProcessor | None:
    """Get the appropriate processor for a dataset.

    All data is stored in wide format (canonical storage).
    """
    processors: dict[str, type] = {
        "CRISPRGeneEffect": GeneEffectWideProcessor,
        "GeneExpression": GeneExpressionWideProcessor,
        "Gene": GeneProcessor,
        "Model": ModelProcessor,
        "OmicsSomaticMutations": MutationsProcessor,
        "ProteomicsMSGygi": ProteinExpressionMSWideProcessor,
        "PRISMCustomMTS028HELFRIDHOCHEGGER": PrismMTS028Processor,
        "PRISMPrimaryRepurposingExtended": PrismPrimaryWideProcessor,
        "PRISMSecondaryDoseResponseCurveParameters": PrismSecondaryProcessor,
    }

    processor_class = processors.get(dataset_name)
    return processor_class() if processor_class else None


def _detect_dataset_from_filename(filename: str) -> str | None:
    """Detect dataset type from filename."""
    filename_lower = filename.lower()

    if (
        "crisprgeneeffect" in filename_lower
        or "crispr_gene_effect" in filename_lower
    ):
        return "CRISPRGeneEffect"
    elif (
        "omicsexpression" in filename_lower
        or "expression" in filename_lower
        and "tpm" in filename_lower
    ):
        return "GeneExpression"
    elif (
        "omicssomaticmutations" in filename_lower
        or "somatic_mutations" in filename_lower
    ):
        return "OmicsSomaticMutations"
    elif (
        "model" in filename_lower and "data" in filename_lower
    ) or filename_lower.startswith("model"):
        return "Model"
    elif filename_lower.startswith("gene") and filename_lower.endswith(".csv"):
        return "Gene"
    elif (
        "modelcondition" in filename_lower
        or "model_condition" in filename_lower
    ):
        return "ModelCondition"
    elif "harmonized_ms_ccle_gygi" in filename_lower:
        return "ProteomicsMSGygi"
    elif "extended_primary_data_matrix" in filename_lower:
        return "PRISMPrimaryRepurposingExtended"
    elif filename_lower == "mts028_helfrid_hochegger_drc_table.csv":
        return "PRISMCustomMTS028HELFRIDHOCHEGGER"
    elif "secondary-screen-dose-response-curve-parameters" in filename_lower:
        return "PRISMSecondaryDoseResponseCurveParameters"

    return None


def handle_exceptions(func: Callable[..., Any]) -> Callable[..., Any]:
    """Decorator to handle and display exceptions gracefully."""

    @functools.wraps(func)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        try:
            return func(*args, **kwargs)
        except (OSError, ValueError, RuntimeError) as e:
            logger.error("Command failed: %s", e)
            console.print(f"[red]Error: {e}[/red]")
            sys.exit(1)

    return wrapper


def _resolve_requested_datasets(datasets: tuple[str, ...]) -> list[str]:
    """Resolve and validate requested dataset names."""
    if not datasets:
        return PHASE_1_DATASETS

    invalid = set(datasets) - set(SUPPORTED_DATASETS)
    if invalid:
        invalid_list = ", ".join(sorted(invalid))
        supported_list = ", ".join(SUPPORTED_DATASETS)
        raise ValueError(
            f"Invalid datasets: {invalid_list}. Available datasets: {supported_list}"
        )

    return list(datasets)


def _load_downloaded_files(
    downloaded_files: dict[str, Path], force: bool = False
) -> None:
    """Load downloaded dataset files into the database."""
    if not get_current_schema_version():
        console.print(
            "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
        )
        return

    # Sort datasets so that dependency tables (e.g. compounds) load before
    # tables that reference them (e.g. drug_response_primary_wide).
    schema = Schema()
    table_order = schema.get_creation_order()

    def _load_order(item: tuple[str, Path]) -> int:
        dataset_name = item[0]
        info = DEPMAP_FILES.get(dataset_name)
        if info and info.table_name in table_order:
            return table_order.index(info.table_name)
        return len(table_order)

    sorted_datasets = sorted(downloaded_files.items(), key=_load_order)
    for dataset_name, file_path in sorted_datasets:
        processor = _get_processor(dataset_name)
        if not processor:
            console.print(
                f"[yellow]Skipping {dataset_name} - processor not yet implemented[/yellow]"
            )
            continue

        console.print(f"[blue]Processing {dataset_name}...[/blue]")
        result = processor.process_file(file_path, force_reload=force)

        if result.status == "success":
            console.print(
                f"[green]✓ {dataset_name}: {result.records_inserted:,} records loaded[/green]"
            )
        elif result.status == "skipped":
            console.print(
                f"[yellow]- {dataset_name}: {result.records_skipped:,} records already exist[/yellow]"
            )
        else:
            console.print(
                f"[red]✗ {dataset_name}: {result.error_message}[/red]"
            )


def _require_initialized_database() -> bool:
    """Return True when the database schema exists, otherwise print help."""
    if get_current_schema_version():
        return True

    console.print(
        "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
    )
    return False


def _render_dataframe(df: Any, output_format: QueryFormat, title: str) -> None:
    """Render a DataFrame for CLI output."""
    if df.empty:
        console.print("[yellow]No results found[/yellow]")
        return

    if output_format == "table":
        result_table = Table(title=title)
        for column in df.columns:
            result_table.add_column(str(column), style="cyan")
        for _, row in df.iterrows():
            result_table.add_row(*[str(value) for value in row])
        console.print(result_table)
        return

    if output_format == "csv":
        console.print(df.to_csv(index=False))
        return

    console.print(df.to_json(orient="records", indent=2))


@click.group()
@click.option(
    "--config-file",
    type=click.Path(exists=True, path_type=Path),
    help="Path to configuration file",
)
@click.option("--verbose", "-v", is_flag=True, help="Enable verbose logging")
@click.option("--debug", is_flag=True, help="Enable debug mode")
@click.option(
    "--memory", is_flag=True, help="Use in-memory database for all operations"
)
@click.pass_context
def cli(
    ctx: click.Context,
    config_file: Path | None,
    verbose: bool,
    debug: bool,
    memory: bool,
) -> None:
    """DepMap Database - Build and query local DepMap databases."""
    # Ensure ctx.obj exists
    ctx.ensure_object(dict)

    # Store options in context
    ctx.obj["config_file"] = config_file
    ctx.obj["verbose"] = verbose
    ctx.obj["debug"] = debug
    ctx.obj["memory"] = memory

    # Configure global memory setting if requested
    if memory:
        import os

        os.environ["DEPMAP_DATABASE__MEMORY"] = "true"
        # Force reload of settings and reset database manager
        reload_settings()
        reset_db_manager()

    # Configure logging level if verbose or debug
    if debug:
        import logging

        logging.getLogger().setLevel(logging.DEBUG)
        logger.info("Debug mode enabled")
    elif verbose:
        import logging

        logging.getLogger().setLevel(logging.INFO)
        logger.info("Verbose mode enabled")


@cli.command()
@click.option(
    "--database-path",
    type=click.Path(path_type=Path),
    help="Path to database file",
)
@click.option("--memory", is_flag=True, help="Use in-memory database")
@handle_exceptions
def init(database_path: Path | None, memory: bool) -> None:
    """Initialize the database schema."""
    console.print("[blue]Initializing DepMap database...[/blue]")

    settings = get_settings()

    # Override database settings if provided
    if database_path:
        settings.database.path = database_path
    if memory:
        settings.database.memory = memory

    # Show configuration
    config_table = Table(title="Database Configuration")
    config_table.add_column("Setting", style="cyan")
    config_table.add_column("Value", style="green")

    if memory:
        config_table.add_row("Mode", "In-Memory")
    else:
        config_table.add_row("Database Path", str(settings.database.path))
    config_table.add_row("Max Memory", settings.database.max_memory)

    console.print(config_table)

    # Check if database already exists
    current_version = get_current_schema_version()
    if current_version:
        console.print(
            f"[yellow]Database already exists (version: {current_version})[/yellow]"
        )
        if not click.confirm(
            "Do you want to continue and recreate the schema?"
        ):
            console.print("[yellow]Initialization cancelled.[/yellow]")
            return

    # Create tables
    console.print("[blue]Creating database tables...[/blue]")
    create_tables()

    # Create views (temporarily disabled for wide format)
    # console.print("[blue]Creating predefined views...[/blue]")
    # create_all_views()

    console.print(
        "[green]✓ Database initialization completed successfully![/green]"
    )


@cli.command()
@click.option(
    "--check-updates",
    is_flag=True,
    default=False,
    help="Check DepMap portal for newer releases (requires internet).",
)
@handle_exceptions
def status(*, check_updates: bool) -> None:
    """Show database status and information."""
    settings = get_settings()
    db_manager = get_db_manager()

    # Database info panel
    if settings.database.memory:
        db_info = "[yellow]In-Memory Database[/yellow]"
    else:
        db_path = settings.database.path
        db_exists = db_path.exists() if db_path else False
        db_size = db_path.stat().st_size if db_exists else 0
        db_info = f"""Path: {db_path}
Exists: {"Yes" if db_exists else "No"}
Size: {db_size:,} bytes"""

    console.print(
        Panel(db_info, title="Database Information", title_align="left")
    )

    # Schema version
    schema_version = get_current_schema_version()
    if schema_version:
        console.print(f"[green]Schema Version: {schema_version}[/green]")
    else:
        console.print(
            "[red]No schema found - run 'depmap-db init' first[/red]"
        )
        return

    # Release tracking
    tracker = ReleaseTracker()
    snapshot = tracker.load()
    if snapshot:
        release_lines = [
            f"Configured release: {settings.depmap.release_label}",
            f"Applied release:    {snapshot.release_label}",
            f"Applied at:         {snapshot.generated_at}",
        ]
        # Per-dataset release tracks
        distinct = sorted(set(snapshot.dataset_releases.values()))
        if len(distinct) > 1:
            release_lines.append("")
            release_lines.append("Per-dataset releases:")
            for ds, rl in sorted(snapshot.dataset_releases.items()):
                release_lines.append(f"  {ds}: {rl}")

        console.print(
            Panel(
                "\n".join(release_lines),
                title="Release Tracking",
                title_align="left",
            )
        )
    else:
        console.print(
            "[yellow]No release state found — "
            "run 'depmap-db refresh' to track releases[/yellow]"
        )

    # Check for updates from DepMap portal
    if check_updates:
        _check_for_updates(settings, snapshot)

    # Tables info
    try:
        # Get table names and row counts
        tables_query = """
        SELECT
            table_name,
            (SELECT COUNT(*) FROM information_schema.tables t2 WHERE t2.table_name = t1.table_name) as exists
        FROM information_schema.tables t1
        WHERE table_schema = 'main'
        ORDER BY table_name
        """

        result = db_manager.execute(tables_query)
        tables_data = result.fetchall()

        if tables_data:
            table_info = Table(title="Database Tables")
            table_info.add_column("Table", style="cyan")
            table_info.add_column("Row Count", style="green", justify="right")

            for table_name, _ in tables_data:
                try:
                    count_result = db_manager.execute(
                        f"SELECT COUNT(*) FROM {table_name}"
                    )
                    row_count = fetch_row(count_result)[0]
                    table_info.add_row(table_name, f"{row_count:,}")
                except (OSError, RuntimeError):
                    table_info.add_row(table_name, "Error")

            console.print(table_info)
        else:
            console.print("[yellow]No tables found[/yellow]")

        if db_manager.table_exists("protein_features"):
            protein_stats = fetch_one(
                db_manager.execute(
                    """
                SELECT
                    COUNT(*) AS protein_count,
                    COUNT(*) FILTER (WHERE gene_symbol IS NOT NULL) AS mapped_gene_symbols,
                    COUNT(*) FILTER (WHERE local_gene_id IS NOT NULL) AS mapped_local_genes,
                    MIN(release_label) AS release_label
                FROM protein_features
                WHERE source_dataset = 'ProteomicsMSGygi'
                """
                )
            )
            if protein_stats and int(protein_stats[0]) > 0:
                console.print(
                    Panel(
                        (
                            f"Proteins in bridge: {int(protein_stats[0]):,}\n"
                            f"Mapped to gene symbol: {int(protein_stats[1]):,}\n"
                            f"Mapped to local genes row: {int(protein_stats[2]):,}\n"
                            f"Release track: {protein_stats[3] or 'unknown'}"
                        ),
                        title="Proteomics (Gygi MS)",
                        title_align="left",
                    )
                )

    except (OSError, RuntimeError) as e:
        console.print(f"[red]Error getting table information: {e}[/red]")


def _check_for_updates(
    settings: Any,
    snapshot: Any,
) -> None:
    """Check the DepMap manifest for newer releases than what's applied."""
    import asyncio

    from .downloader.depmap_client import DepMapClient

    async def _fetch_latest() -> str | None:
        client = DepMapClient()
        manifest = await client._fetch_manifest()
        if not manifest:
            return None
        # Find the newest release label across all manifest entries
        newest = max(
            manifest,
            key=lambda e: (e.release_date, e.release),
        )
        return newest.release

    try:
        console.print("[dim]Checking DepMap portal for updates...[/dim]")
        latest = asyncio.run(_fetch_latest())
        if latest is None:
            console.print(
                "[yellow]Could not determine latest release[/yellow]"
            )
            return

        local_label = (
            snapshot.release_label
            if snapshot
            else settings.depmap.release_label
        )
        if latest == local_label:
            console.print(
                f"[green]Up to date — latest release is {latest}[/green]"
            )
        else:
            console.print(
                Panel(
                    (
                        f"Local:  {local_label}\n"
                        f"Latest: [bold]{latest}[/bold]\n\n"
                        "Run [cyan]depmap-db refresh[/cyan] to update."
                    ),
                    title="[yellow]Update Available[/yellow]",
                    title_align="left",
                    border_style="yellow",
                )
            )
    except Exception as e:  # noqa: BLE001
        console.print(f"[yellow]Could not check for updates: {e}[/yellow]")


@cli.command()
@click.option(
    "--view",
    type=click.Choice(get_available_views()),
    help="Specific view to query",
)
@click.option("--limit", type=int, default=10, help="Number of rows to return")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    help="Output format",
)
@handle_exceptions
def query(view: str | None, limit: int, output_format: str) -> None:
    """Run predefined queries on the database."""
    db_manager = get_db_manager()

    # Check if database is initialized
    if not get_current_schema_version():
        console.print(
            "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
        )
        return

    if not view:
        # Show available views
        console.print("[blue]Available predefined views:[/blue]")
        views_table = Table()
        views_table.add_column("View Name", style="cyan")
        views_table.add_column("Description", style="white")

        # TODO: Add view descriptions from ViewManager
        available_views = get_available_views()
        for view_name in available_views:
            views_table.add_row(view_name, "Predefined query view")

        console.print(views_table)
        return

    # Execute the view query
    console.print(f"[blue]Querying view: {view}[/blue]")

    query_sql = f"SELECT * FROM {view} LIMIT {limit}"

    try:
        if output_format == "table":
            df = db_manager.fetch_df(query_sql)

            if df.empty:
                console.print("[yellow]No results found[/yellow]")
                return

            # Create rich table
            result_table = Table(title=f"Results from {view} (limit {limit})")

            # Add columns
            for col in df.columns:
                result_table.add_column(str(col), style="cyan")

            # Add rows
            for _, row in df.head(limit).iterrows():
                result_table.add_row(*[str(val) for val in row])

            console.print(result_table)

        elif output_format == "csv":
            df = db_manager.fetch_df(query_sql)
            console.print(df.to_csv(index=False))

        elif output_format == "json":
            df = db_manager.fetch_df(query_sql)
            console.print(df.to_json(orient="records", indent=2))

    except (OSError, RuntimeError) as e:
        console.print(f"[red]Query failed: {e}[/red]")


@cli.command()
@click.option(
    "--datasets",
    multiple=True,
    help="Specific datasets to download (default: Phase 1 datasets)",
)
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path),
    help="Directory for caching downloads",
)
@click.option(
    "--force", is_flag=True, help="Force re-download even if files exist"
)
@click.option(
    "--load-data", is_flag=True, help="Also load downloaded data into database"
)
@handle_exceptions
def download(
    datasets: tuple[str, ...],
    cache_dir: Path | None,
    force: bool,
    load_data: bool,
) -> None:
    """Download DepMap data files."""
    from .downloader.depmap_client import (
        download_datasets_sync,
        get_download_sources_sync,
    )

    requested_datasets = _resolve_requested_datasets(datasets)

    console.print(
        f"[blue]Downloading datasets: {', '.join(requested_datasets)}[/blue]"
    )

    # Set up file manager
    file_manager = FileManager(cache_dir)

    # Show cache status
    cache_stats = file_manager.get_cache_stats()
    if cache_stats["cached_datasets"] > 0:
        console.print(
            f"[green]Cache: {cache_stats['cached_datasets']} files ({cache_stats['total_size_formatted']})[/green]"
        )

    try:
        # Download files
        console.print("[blue]Starting downloads...[/blue]")
        downloaded_files = download_datasets_sync(
            requested_datasets, cache_dir
        )
        download_sources = get_download_sources_sync(requested_datasets)

        # Register downloads with file manager
        for dataset_name, file_path in downloaded_files.items():
            source_url = download_sources[dataset_name].url
            file_manager.register_download(dataset_name, file_path, source_url)

        # Show results
        results_table = Table(title="Download Results")
        results_table.add_column("Dataset", style="cyan")
        results_table.add_column("File", style="white")
        results_table.add_column("Size", style="green", justify="right")

        for dataset_name, file_path in downloaded_files.items():
            file_size = file_path.stat().st_size
            from .utils.helpers import format_file_size

            results_table.add_row(
                dataset_name, file_path.name, format_file_size(file_size)
            )

        console.print(results_table)
        console.print(
            f"[green]✓ Successfully downloaded {len(downloaded_files)} files[/green]"
        )

        if load_data:
            console.print("[blue]Loading data into database...[/blue]")
            _load_downloaded_files(downloaded_files, force=force)
            console.print("[green]✓ Data loading completed[/green]")

    except (OSError, RuntimeError) as e:
        console.print(f"[red]Download failed: {e}[/red]")
        logger.error("Download failed: %s", e)
        raise


@cli.command()
@click.option(
    "--folder",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
    help="Folder containing DepMap CSV files",
)
@click.option(
    "--force", is_flag=True, help="Force reload even if data already exists"
)
@click.option(
    "--pattern", default="*.csv", help="File pattern to match (default: *.csv)"
)
@handle_exceptions
def load_folder(folder: Path, force: bool, pattern: str) -> None:
    """Load all DepMap files from a folder into the database."""
    console.print(f"[blue]Loading DepMap files from: {folder}[/blue]")

    # Check database is initialized
    if not get_current_schema_version():
        console.print(
            "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
        )
        return

    # Find CSV files in the folder
    csv_files = list(folder.glob(pattern))
    if not csv_files:
        console.print(
            f"[yellow]No files found matching pattern '{pattern}' in {folder}[/yellow]"
        )
        return

    console.print(f"[green]Found {len(csv_files)} files to process[/green]")

    # Process each file
    results = []
    processed_count = 0

    for file_path in csv_files:
        # Detect dataset type from filename
        dataset_name = _detect_dataset_from_filename(file_path.name)

        if not dataset_name:
            console.print(
                f"[yellow]Skipping {file_path.name} - cannot detect dataset type[/yellow]"
            )
            continue

        # Get processor
        processor = _get_processor(dataset_name)

        if not processor:
            console.print(
                f"[yellow]Skipping {file_path.name} - no processor for {dataset_name}[/yellow]"
            )
            continue

        # Show file info
        file_size = file_path.stat().st_size
        from .utils.helpers import format_file_size

        console.print(
            f"[cyan]Processing {file_path.name} → {dataset_name} ({format_file_size(file_size)})[/cyan]"
        )

        try:
            result = processor.process_file(file_path, force_reload=force)
            results.append((dataset_name, result))

            if result.status == "success":
                console.print(
                    f"  [green]✓ {result.records_inserted:,} records loaded[/green]"
                )
                processed_count += 1
            elif result.status == "skipped":
                console.print(
                    f"  [yellow]- {result.records_skipped:,} records already exist (use --force to reload)[/yellow]"
                )
            else:
                console.print(f"  [red]✗ Failed: {result.error_message}[/red]")

            if result.warnings:
                console.print(
                    f"  [yellow]Warnings: {len(result.warnings)}[/yellow]"
                )

        except (OSError, ValueError, RuntimeError) as e:
            console.print(f"  [red]✗ Error: {e}[/red]")
            logger.error("Failed to process %s: %s", file_path, e)

    # Show summary
    console.print("\n[blue]Summary:[/blue]")
    console.print(f"  Files found: {len(csv_files)}")
    console.print(f"  Files processed: {processed_count}")

    if results:
        summary_table = Table(title="Loading Results")
        summary_table.add_column("Dataset", style="cyan")
        summary_table.add_column("Status", style="white")
        summary_table.add_column("Records", style="green", justify="right")
        summary_table.add_column("Time", style="blue", justify="right")

        for dataset_name, result in results:
            status_color = (
                "green"
                if result.status == "success"
                else "yellow"
                if result.status == "skipped"
                else "red"
            )
            status_text = (
                f"[{status_color}]{result.status.title()}[/{status_color}]"
            )

            records_text = (
                f"{result.records_inserted:,}"
                if result.status == "success"
                else f"{result.records_skipped:,}"
            )
            time_text = f"{result.processing_time_seconds:.1f}s"

            summary_table.add_row(
                dataset_name, status_text, records_text, time_text
            )

        console.print(summary_table)

    # Show database status
    console.print("\n[green]✓ Folder loading completed[/green]")


@cli.command()
@click.option(
    "--datasets",
    multiple=True,
    help="Specific datasets to refresh (default: Phase 1 datasets)",
)
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path),
    help="Directory for cached downloads and release tracking",
)
@click.option(
    "--apply/--plan-only",
    default=False,
    help="Apply the refresh plan instead of only showing it",
)
@click.option(
    "--force",
    is_flag=True,
    help="Force reload into the database when applying",
)
@click.option(
    "--load-data",
    is_flag=True,
    help="Also load refreshed datasets into the database when applying",
)
@handle_exceptions
def refresh(
    datasets: tuple[str, ...],
    cache_dir: Path | None,
    apply: bool,
    force: bool,
    load_data: bool,
) -> None:
    """Plan or apply a refresh for the configured DepMap release."""
    requested_datasets = _resolve_requested_datasets(datasets)
    file_manager = FileManager(cache_dir)
    tracker = None
    if cache_dir:
        tracker = ReleaseTracker(cache_dir / "release_state.json")
    planner = RefreshPlanner(file_manager=file_manager, tracker=tracker)
    plan = planner.build_plan(requested_datasets)

    console.print(
        f"[blue]Refresh plan for release '{plan.snapshot.release_label}'[/blue]"
    )
    console.print(f"[cyan]Reason:[/cyan] {plan.reason}")
    console.print(
        f"[cyan]Cached:[/cyan] {', '.join(plan.cached_datasets) if plan.cached_datasets else 'none'}"
    )
    console.print(
        f"[cyan]To download:[/cyan] {', '.join(plan.datasets_to_download) if plan.datasets_to_download else 'none'}"
    )

    if not apply:
        console.print(
            "[yellow]Plan only. Re-run with --apply to download and record this release.[/yellow]"
        )
        return

    downloaded_files: dict[str, Path] = {}
    if plan.datasets_to_download:
        from .downloader.depmap_client import (
            download_datasets_sync,
            get_download_sources_sync,
        )

        console.print("[blue]Downloading refresh datasets...[/blue]")
        downloaded_files = download_datasets_sync(
            plan.datasets_to_download, cache_dir
        )
        download_sources = get_download_sources_sync(plan.datasets_to_download)

        for dataset_name, file_path in downloaded_files.items():
            source_url = download_sources[dataset_name].url
            file_manager.register_download(dataset_name, file_path, source_url)
    else:
        console.print("[green]No downloads needed for this release.[/green]")

    planner.mark_applied(plan.snapshot)
    console.print("[green]✓ Recorded applied release state[/green]")

    if load_data and downloaded_files:
        console.print("[blue]Loading refreshed data into database...[/blue]")
        _load_downloaded_files(downloaded_files, force=force)
        console.print("[green]✓ Refresh data loading completed[/green]")


@cli.command()
@click.option("--sql", help="Custom SQL query to execute")
@click.option(
    "--file",
    "sql_file",
    type=click.Path(exists=True, path_type=Path),
    help="File containing SQL query",
)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    help="Output format",
)
@handle_exceptions
def sql(sql: str | None, sql_file: Path | None, output_format: str) -> None:
    """Execute custom SQL queries."""
    db_manager = get_db_manager()

    # Check if database is initialized
    if not get_current_schema_version():
        console.print(
            "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
        )
        return

    # Get SQL query
    if sql_file:
        query_sql = sql_file.read_text()
    elif sql:
        query_sql = sql
    else:
        console.print(
            "[red]Please provide either --sql or --file option[/red]"
        )
        return

    console.print("[blue]Executing SQL query...[/blue]")

    try:
        if output_format == "table":
            df = db_manager.fetch_df(query_sql)

            if df.empty:
                console.print("[yellow]No results returned[/yellow]")
                return

            # Create rich table
            result_table = Table(title="Query Results")

            # Add columns
            for col in df.columns:
                result_table.add_column(str(col), style="cyan")

            # Add rows (limit to first 50 for display)
            for _, row in df.head(50).iterrows():
                result_table.add_row(*[str(val) for val in row])

            if len(df) > 50:
                console.print(
                    f"[yellow]Showing first 50 of {len(df)} results[/yellow]"
                )

            console.print(result_table)

        elif output_format == "csv":
            df = db_manager.fetch_df(query_sql)
            console.print(df.to_csv(index=False))

        elif output_format == "json":
            df = db_manager.fetch_df(query_sql)
            console.print(df.to_json(orient="records", indent=2))

    except (OSError, RuntimeError) as e:
        console.print(f"[red]Query failed: {e}[/red]")


@cli.command()
@click.option(
    "--output",
    "-o",
    type=click.Path(path_type=Path),
    required=True,
    help="Output CSV file path",
)
@click.option(
    "--data-type",
    type=click.Choice(
        ["expression", "crispr", "integrated", "matched", "joint"]
    ),
    required=True,
    help="Type of data to export: expression, crispr, integrated, matched, or joint (perfectly matched CRISPR + expression)",
)
@click.option(
    "--filter",
    "models_filter",
    help="SQL WHERE clause to filter models (e.g., \"oncotree_lineage = 'Lung'\")",
)
@click.option(
    "--genes",
    help="Comma-separated list of genes to include (for integrated export only)",
)
@handle_exceptions
def export(
    output: Path,
    data_type: str,
    models_filter: str | None,
    genes: str | None,
) -> None:
    """Export data from database to CSV file.

    Examples:

      # Export all gene expression data
      depmap-db export -o expression.csv --data-type expression

      # Export CRISPR data for lung cancer only
      depmap-db export -o lung_crispr.csv --data-type crispr --filter "oncotree_lineage = 'Lung'"

      # Export integrated expression + dependency for specific genes
      depmap-db export -o tp53_myc.csv --data-type integrated --genes TP53,MYC

      # Export expression data matched to CRISPR (only models and genes in CRISPR)
      depmap-db export -o matched_expression.csv --data-type matched

      # Export perfectly matched CRISPR + expression for correlation analysis
      depmap-db export -o matched --data-type joint
    """
    from .export import (
        export_gene_effects_csv,
        export_gene_expression_csv,
        export_integrated_data_csv,
        export_joint_crispr_expression_csv,
        export_matched_expression_csv,
    )

    # Check if database is initialized
    if not get_current_schema_version():
        console.print(
            "[red]Database not initialized. Run 'depmap-db init' first.[/red]"
        )
        return

    console.print(f"[blue]Exporting {data_type} data...[/blue]")

    try:
        if data_type == "expression":
            num_models = export_gene_expression_csv(
                output_path=output, models_filter=models_filter
            )
            console.print(
                f"[green]✓ Exported {num_models:,} models to {output}[/green]"
            )

        elif data_type == "crispr":
            num_models = export_gene_effects_csv(
                output_path=output, models_filter=models_filter
            )
            console.print(
                f"[green]✓ Exported {num_models:,} models to {output}[/green]"
            )

        elif data_type == "integrated":
            genes_list = None
            if genes:
                genes_list = [g.strip() for g in genes.split(",")]
                console.print(
                    f"[cyan]Including genes: {', '.join(genes_list)}[/cyan]"
                )

            num_models = export_integrated_data_csv(
                output_path=output,
                genes_to_include=genes_list,
                models_filter=models_filter,
            )
            console.print(
                f"[green]✓ Exported {num_models:,} models to {output}[/green]"
            )

        elif data_type == "matched":
            console.print(
                "[cyan]Matching expression data to CRISPR data...[/cyan]"
            )
            result = export_matched_expression_csv(
                output_path=output,
                models_filter=models_filter,
                report_missing=True,
            )

            if result["models_exported"] > 0:
                console.print(
                    f"[green]✓ Exported {result['models_exported']:,} models with {result['genes_exported']:,} genes to {output}[/green]"
                )
                console.print(
                    f"[cyan]  Models in both datasets: {result['models_in_both']:,}/{result['total_crispr_models']:,} CRISPR models[/cyan]"
                )
                console.print(
                    f"[cyan]  Genes in both datasets: {result['genes_in_both']:,}/{result['total_crispr_genes']:,} CRISPR genes[/cyan]"
                )

                if result["models_in_crispr_not_expression"] > 0:
                    console.print(
                        f"[yellow]  ⚠️  {result['models_in_crispr_not_expression']:,} CRISPR models missing in expression data[/yellow]"
                    )
                if result["genes_in_crispr_not_expression"] > 0:
                    console.print(
                        f"[yellow]  ⚠️  {result['genes_in_crispr_not_expression']:,} CRISPR genes missing in expression data[/yellow]"
                    )
            else:
                console.print(
                    "[red]✗ No overlapping data found between CRISPR and expression[/red]"
                )
                return

        elif data_type == "joint":
            # For joint export, we need two output files
            # Generate filenames based on the provided output path
            output_stem = output.stem
            output_dir = output.parent

            expression_output = output_dir / f"{output_stem}_expression.csv"
            crispr_output = output_dir / f"{output_stem}_crispr.csv"

            console.print(
                "[cyan]Exporting perfectly matched CRISPR + expression datasets...[/cyan]"
            )
            console.print(f"[cyan]  Expression → {expression_output}[/cyan]")
            console.print(f"[cyan]  CRISPR     → {crispr_output}[/cyan]")

            result = export_joint_crispr_expression_csv(
                expression_output_path=expression_output,
                crispr_output_path=crispr_output,
                models_filter=models_filter,
                report_missing=True,
            )

            if result["models_exported"] > 0:
                console.print(
                    "\n[green]✓ Successfully exported perfectly matched datasets![/green]"
                )
                console.print(
                    f"[green]  {result['models_exported']:,} models × {result['genes_exported']:,} genes[/green]"
                )
                console.print(
                    f"[cyan]  Expression: {expression_output.name} ({result['expression_file_size_bytes']:,} bytes)[/cyan]"
                )
                console.print(
                    f"[cyan]  CRISPR:     {crispr_output.name} ({result['crispr_file_size_bytes']:,} bytes)[/cyan]"
                )

                # Show what was excluded
                excluded = []
                if result["models_in_crispr_not_expression"] > 0:
                    excluded.append(
                        f"{result['models_in_crispr_not_expression']:,} CRISPR-only models"
                    )
                if result["genes_in_crispr_not_expression"] > 0:
                    excluded.append(
                        f"{result['genes_in_crispr_not_expression']:,} CRISPR-only genes"
                    )
                if result["models_in_expression_not_crispr"] > 0:
                    excluded.append(
                        f"{result['models_in_expression_not_crispr']:,} expression-only models"
                    )
                if result["genes_in_expression_not_crispr"] > 0:
                    excluded.append(
                        f"{result['genes_in_expression_not_crispr']:,} expression-only genes"
                    )

                if excluded:
                    console.print(
                        f"\n[yellow]  Excluded: {', '.join(excluded)}[/yellow]"
                    )

                console.print(
                    "\n[bold green]Both files contain identical models and genes - ready for correlation analysis![/bold green]"
                )
            else:
                console.print(
                    "[red]✗ No overlapping data found between CRISPR and expression[/red]"
                )
                return

        # Show file info (skip for joint export since we show it inline)
        if data_type != "joint":
            file_size = output.stat().st_size
            from .utils.helpers import format_file_size

            console.print(
                f"[cyan]File size: {format_file_size(file_size)}[/cyan]"
            )

    except (OSError, RuntimeError) as e:
        console.print(f"[red]Export failed: {e}[/red]")
        logger.error("Export failed: %s", e)
        raise


@cli.group()
def gene() -> None:
    """Gene-centric query helpers on the local wide matrices."""


@gene.command("dependency-summary")
@click.argument("gene_symbol")
@click.option(
    "--group-by",
    type=click.Choice(["lineage", "disease"]),
    default="lineage",
    show_default=True,
    help="Group dependency values by lineage or primary disease.",
)
@click.option("--limit", type=int, default=15, show_default=True)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def gene_dependency_summary(
    gene_symbol: str,
    group_by: SummaryGrouping,
    limit: int,
    output_format: QueryFormat,
) -> None:
    """Summarize dependency for a gene across cancer groups."""
    if not _require_initialized_database():
        return

    service = GeneQueryService()
    df = service.get_dependency_summary(
        gene_symbol, group_by=group_by, limit=limit
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Dependency summary for {gene_symbol} by {group_by}",
    )


@gene.command("dependency-models")
@click.argument("gene_symbol")
@click.option("--lineage", help="Exact OncoTree lineage filter.")
@click.option("--disease", help="Exact OncoTree primary disease filter.")
@click.option("--limit", type=int, help="Optional row limit.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write matching rows to CSV at this path.",
)
@handle_exceptions
def gene_dependency_models(
    gene_symbol: str,
    lineage: str | None,
    disease: str | None,
    limit: int | None,
    output_format: QueryFormat,
    output_path: Path | None,
) -> None:
    """Return or export per-model dependency values for a gene."""
    if not _require_initialized_database():
        return

    service = GeneQueryService()
    if output_path is not None:
        row_count = service.export_dependency_models_csv(
            gene_symbol,
            output_path,
            lineage=lineage,
            disease=disease,
            limit=limit,
        )
        console.print(
            f"[green]✓ Exported {row_count:,} dependency rows to {output_path}[/green]"
        )
        return

    df = service.get_dependency_models(
        gene_symbol,
        lineage=lineage,
        disease=disease,
        limit=limit,
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Dependency models for {gene_symbol}",
    )


@gene.command("expression-summary")
@click.argument("gene_symbol")
@click.option(
    "--group-by",
    type=click.Choice(["lineage", "disease"]),
    default="lineage",
    show_default=True,
    help="Group expression values by lineage or primary disease.",
)
@click.option("--limit", type=int, default=15, show_default=True)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def gene_expression_summary(
    gene_symbol: str,
    group_by: SummaryGrouping,
    limit: int,
    output_format: QueryFormat,
) -> None:
    """Summarize expression for a gene across cancer groups."""
    if not _require_initialized_database():
        return

    service = GeneQueryService()
    df = service.get_expression_summary(
        gene_symbol, group_by=group_by, limit=limit
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Expression summary for {gene_symbol} by {group_by}",
    )


@gene.command("dependency-by-mutation")
@click.argument("gene_symbol")
@click.option(
    "--mutation-gene",
    required=True,
    help="Gene used to define mutant vs WT cohorts.",
)
@click.option(
    "--mutation-class",
    type=click.Choice(["any", "likely_lof", "hotspot", "driver"]),
    default="any",
    show_default=True,
    help="Mutation class used to call a model mutant.",
)
@click.option("--lineage", help="Exact OncoTree lineage filter.")
@click.option("--disease", help="Exact OncoTree primary disease filter.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def gene_dependency_by_mutation(
    gene_symbol: str,
    mutation_gene: str,
    mutation_class: MutationClass,
    lineage: str | None,
    disease: str | None,
    output_format: QueryFormat,
) -> None:
    """Compare dependency values between mutant and wild-type cohorts."""
    if not _require_initialized_database():
        return

    service = GeneQueryService()
    df = service.get_dependency_by_mutation(
        gene_symbol,
        mutation_gene=mutation_gene,
        mutation_class=mutation_class,
        lineage=lineage,
        disease=disease,
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Dependency for {gene_symbol} stratified by {mutation_gene} {mutation_class} mutation status",
    )


@cli.group()
def model() -> None:
    """Model-centric query helpers."""


@model.command("mutations")
@click.argument("cell_line")
@click.option("--gene", help="Filter to a single mutated gene.")
@click.option(
    "--lof-only",
    is_flag=True,
    help="Only include likely loss-of-function events.",
)
@click.option(
    "--hotspot-only", is_flag=True, help="Only include hotspot events."
)
@click.option(
    "--driver-only", is_flag=True, help="Only include Hess-driver events."
)
@click.option("--limit", type=int, help="Optional row limit.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def model_mutations(
    cell_line: str,
    gene: str | None,
    lof_only: bool,
    hotspot_only: bool,
    driver_only: bool,
    limit: int | None,
    output_format: QueryFormat,
) -> None:
    """List mutation events for a model/cell line."""
    if not _require_initialized_database():
        return

    service = MutationQueryService()
    df = service.get_model_mutations(
        cell_line,
        gene=gene,
        lof_only=lof_only,
        hotspot_only=hotspot_only,
        driver_only=driver_only,
        limit=limit,
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Mutation events for {cell_line}",
    )


@cli.group()
def lineage() -> None:
    """Lineage-centric query helpers."""


@lineage.command("mutation-frequency")
@click.argument("lineage_name")
@click.option("--limit", type=int, default=20, show_default=True)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def lineage_mutation_frequency(
    lineage_name: str,
    limit: int,
    output_format: QueryFormat,
) -> None:
    """Rank frequently mutated genes in a lineage."""
    if not _require_initialized_database():
        return

    service = MutationQueryService()
    df = service.get_lineage_mutation_frequency(lineage_name, limit=limit)
    _render_dataframe(
        df,
        output_format,
        title=f"Mutation frequency in {lineage_name}",
    )


@cli.group()
def protein() -> None:
    """Protein-centric query helpers for the Gygi MS proteomics matrix."""


@protein.command("mapping-summary")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def protein_mapping_summary(output_format: QueryFormat) -> None:
    """Summarize UniProt→gene bridge coverage for proteomics."""
    if not _require_initialized_database():
        return

    service = ProteinQueryService()
    df = service.get_mapping_summary()
    _render_dataframe(df, output_format, title="Proteomics bridge summary")


@protein.command("search")
@click.argument("term")
@click.option(
    "--mapped-only",
    is_flag=True,
    help="Only show proteins mapped to local genes.",
)
@click.option("--limit", type=int, default=20, show_default=True)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def protein_search(
    term: str,
    mapped_only: bool,
    limit: int,
    output_format: QueryFormat,
) -> None:
    """Search protein bridge rows by accession, gene symbol, or label."""
    if not _require_initialized_database():
        return

    service = ProteinQueryService()
    df = service.search_proteins(term, mapped_only=mapped_only, limit=limit)
    _render_dataframe(df, output_format, title=f"Protein search: {term}")


@protein.command("expression-summary")
@click.argument("protein_query")
@click.option(
    "--group-by",
    type=click.Choice(["lineage", "disease"]),
    default="lineage",
    show_default=True,
    help="Group abundance values by lineage or primary disease.",
)
@click.option("--limit", type=int, default=15, show_default=True)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "csv", "json"]),
    default="table",
    show_default=True,
)
@handle_exceptions
def protein_expression_summary(
    protein_query: str,
    group_by: SummaryGrouping,
    limit: int,
    output_format: QueryFormat,
) -> None:
    """Summarize Gygi MS protein abundance across cancer groups."""
    if not _require_initialized_database():
        return

    service = ProteinQueryService()
    df = service.get_expression_summary(
        protein_query,
        group_by=group_by,
        limit=limit,
    )
    _render_dataframe(
        df,
        output_format,
        title=f"Protein abundance summary for {protein_query} by {group_by}",
    )


@cli.group()
def polars() -> None:
    """Export raw tables or curated datasets for lazy Polars analysis."""


@polars.command("export")
@click.option(
    "--table",
    "tables",
    multiple=True,
    type=click.Choice(SUPPORTED_POLARS_TABLES),
    help="Raw DuckDB table(s) to export as Parquet snapshots.",
)
@click.option(
    "--dataset",
    "datasets",
    multiple=True,
    type=click.Choice(SUPPORTED_POLARS_DATASETS),
    help="Curated Polars-ready dataset(s) to export as Parquet snapshots.",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    help="Directory for Parquet snapshots (default: data/polars).",
)
@click.option(
    "--database-path",
    type=click.Path(exists=True, path_type=Path),
    help="Optional explicit DuckDB database path.",
)
@click.option(
    "--overwrite",
    is_flag=True,
    help="Rewrite snapshots even when existing files look current.",
)
@handle_exceptions
def polars_export(
    tables: tuple[str, ...],
    datasets: tuple[str, ...],
    output_dir: Path | None,
    database_path: Path | None,
    overwrite: bool,
) -> None:
    """Export Polars snapshots for raw tables and/or curated long datasets."""
    if not tables and not datasets:
        raise ValueError(
            "Please pass at least one --table and/or --dataset value."
        )

    exported_paths: list[tuple[str, str, Path]] = []

    if tables:
        exported_tables = export_polars_tables(
            output_dir=output_dir,
            tables=tables,
            overwrite=overwrite,
            db_path=database_path,
        )
        exported_paths.extend(
            ("table", name, path) for name, path in exported_tables.items()
        )

    if datasets:
        exported_datasets = export_polars_datasets(
            output_dir=output_dir,
            datasets=datasets,
            overwrite=overwrite,
            db_path=database_path,
        )
        exported_paths.extend(
            ("dataset", name, path) for name, path in exported_datasets.items()
        )

    results_table = Table(title="Polars Export Results")
    results_table.add_column("Kind", style="cyan")
    results_table.add_column("Name", style="white")
    results_table.add_column("Parquet", style="green")

    for kind, name, path in exported_paths:
        results_table.add_row(kind, name, str(path))

    console.print(results_table)
    console.print(
        f"[green]✓ Exported {len(exported_paths)} Polars snapshot(s)[/green]"
    )


if __name__ == "__main__":
    cli()
