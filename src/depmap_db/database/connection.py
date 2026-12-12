"""Database connection management for DuckDB."""

import contextlib
from collections.abc import Generator
from pathlib import Path
from types import TracebackType
from typing import Any

import duckdb
import pandas as pd

from ..config import AppSettings, get_logger, get_settings
from ..remote import Remote, inline_parameters

logger = get_logger(__name__)


class DatabaseManager:
    """Manages DuckDB database connections and operations."""

    def __init__(
        self,
        db_path: Path | None = None,
        *,
        remote: Remote | None = None,
        read_only: bool = False,
    ) -> None:
        """Initialize database manager.

        Args:
            db_path: Optional path to database file. If None, uses settings.
            remote: Borrowed connection and schema to query instead of a
                local file. Its connection is never closed here, table names
                are qualified with its schema, and parameters are inlined
                (see :mod:`depmap_db.remote`). Settings are not needed.
            read_only: Open the local database file read-only, so readers do
                not conflict with another process (such as the Quack service)
                holding it open.
        """
        self.remote = remote
        self.read_only = read_only
        self._db_path = db_path
        self._settings: AppSettings | None = None
        self._connection: duckdb.DuckDBPyConnection | None = (
            remote.con if remote is not None else None
        )

    @classmethod
    def for_source(
        cls, source: str | Path | Remote | None
    ) -> "DatabaseManager":
        """Create a read-only manager for a path, a :class:`Remote`, or the default.

        Args:
            source: Local database path, :class:`Remote`, or ``None`` for the
                configured path.

        Returns:
            Database manager for that source.
        """
        if isinstance(source, Remote):
            return cls(remote=source)
        return cls(
            db_path=Path(source) if source is not None else None,
            read_only=True,
        )

    @property
    def settings(self) -> AppSettings:
        """Application settings, loaded on first use."""
        if self._settings is None:
            self._settings = get_settings()
        return self._settings

    @property
    def db_path(self) -> Path:
        """Local database file path (explicit, else from settings)."""
        return self._db_path or self.settings.database.path

    def table(self, name: str) -> str:
        """Return *name* qualified for this manager's source.

        Args:
            name: Unqualified table or view name.

        Returns:
            ``"<schema>.<name>"`` for a remote source, otherwise *name*.
        """
        if self.remote is None:
            return name
        return f"{self.remote.schema}.{name}"

    def _get_connection_string(self) -> str:
        """Get the database connection string."""
        if self.settings.database.memory:
            return ":memory:"
        return str(self.db_path)

    def connect(self) -> duckdb.DuckDBPyConnection:
        """Establish database connection."""
        if self._connection is None:
            connection_string = self._get_connection_string()
            logger.info("Connecting to database: %s", connection_string)

            # Ensure directory exists for file-based databases
            if (
                not self.settings.database.memory
                and self.db_path
                and not self.read_only
            ):
                self.db_path.parent.mkdir(parents=True, exist_ok=True)

            self._connection = duckdb.connect(
                connection_string, read_only=self.read_only
            )

            # Configure DuckDB settings
            if self.settings.database.threads:
                self._connection.execute(
                    f"SET threads TO {self.settings.database.threads}"
                )

            self._connection.execute(
                f"SET max_memory = '{self.settings.database.max_memory}'"
            )

            # Enable progress bar for long-running queries
            self._connection.execute("SET enable_progress_bar = true")

            logger.info("Database connection established successfully")

        return self._connection

    def disconnect(self) -> None:
        """Close database connection (a borrowed remote one is left open)."""
        if self.remote is not None:
            return
        if self._connection is not None:
            self._connection.close()
            self._connection = None
            logger.info("Database connection closed")

    def execute(self, query: str, parameters: list[Any] | None = None) -> Any:
        """Execute a SQL query.

        Args:
            query: SQL query string
            parameters: Optional query parameters

        Returns:
            Query result
        """
        conn = self.connect()
        if parameters and self.remote is not None:
            return conn.execute(inline_parameters(query, parameters))
        if parameters:
            return conn.execute(query, parameters)
        return conn.execute(query)

    def execute_many(self, query: str, parameters_list: list[Any]) -> None:
        """Execute a SQL query with multiple parameter sets.

        Args:
            query: SQL query string
            parameters_list: List of parameter tuples
        """
        conn = self.connect()
        conn.executemany(query, parameters_list)

    def fetch_df(
        self, query: str, parameters: list[Any] | None = None
    ) -> pd.DataFrame:
        """Execute query and return results as pandas DataFrame.

        Args:
            query: SQL query string
            parameters: Optional query parameters

        Returns:
            pandas.DataFrame with query results
        """
        result = self.execute(query, parameters)
        return result.df()

    def table_exists(self, table_name: str) -> bool:
        """Check if a table exists in the database.

        Args:
            table_name: Name of the table to check

        Returns:
            True if table exists, False otherwise
        """
        try:
            self.connect().sql(
                f"SELECT * FROM {self.table(table_name)} LIMIT 0"
            )
        except duckdb.CatalogException:
            return False
        return True

    def get_table_info(self, table_name: str) -> list[Any]:
        """Get information about table columns.

        Args:
            table_name: Name of the table

        Returns:
            List of column information tuples
        """
        if not self.table_exists(table_name):
            raise ValueError(f"Table '{table_name}' does not exist")

        result = self.execute(f"PRAGMA table_info('{self.table(table_name)}')")
        return list(result.fetchall())

    def __enter__(self) -> "DatabaseManager":
        """Context manager entry."""
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        """Context manager exit."""
        self.disconnect()


# Global database manager instance
_db_manager: DatabaseManager | None = None


def get_db_manager() -> DatabaseManager:
    """Get the global database manager instance."""
    global _db_manager
    if _db_manager is None:
        _db_manager = DatabaseManager()
    return _db_manager


@contextlib.contextmanager
def get_db_connection() -> Generator[duckdb.DuckDBPyConnection]:
    """Context manager for database connections.

    Yields:
        DuckDB connection
    """
    manager = get_db_manager()
    try:
        yield manager.connect()
    finally:
        # Connection is managed by the manager, so we don't close it here
        # This allows connection reuse across multiple context manager calls
        pass


def reset_db_manager() -> None:
    """Reset the global database manager (useful for testing)."""
    global _db_manager
    if _db_manager is not None:
        _db_manager.disconnect()
        _db_manager = None
