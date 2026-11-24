"""The SQLite schema of the local database, translated from the MySQL schema.

`scripts/database_structure.sql` (a phpMyAdmin dump) is the only schema that is maintained by
hand. A local database (`db_address = -`) is created from its translation, made when the
database is created, so the two backends cannot drift apart:

- every `CREATE TABLE` with its columns, in dump order; MySQL types become SQLite type names
  with the same affinity (int -> INTEGER, varchar/text -> TEXT, blob/varbinary -> BLOB,
  float -> REAL, datetime -> TEXT); UNSIGNED, COLLATE, ENGINE and CHARSET are dropped;
- `ALTER TABLE ... ADD PRIMARY KEY` becomes the table's primary key. A single integer key column
  that the dump makes AUTO_INCREMENT becomes `INTEGER PRIMARY KEY AUTOINCREMENT`, so ids are
  never reused, as in InnoDB;
- `ADD UNIQUE KEY` becomes a UNIQUE constraint, `ADD KEY` a `CREATE INDEX <table>__<key>`
  (index names are global in SQLite);
- foreign keys are kept as table constraints. SQLite enforces them only with
  `PRAGMA foreign_keys = ON`, which StructMAn does not set: inserts behave like MySQL's
  INSERT IGNORE and repairDB deletes dependent rows itself.

Run as a script to print the translation: `python -m structman.lib.database.sqlite_schema`.
"""

import gzip
import re
import sys
from dataclasses import dataclass, field

TYPE_AFFINITY = {
    'tinyint': 'INTEGER', 'smallint': 'INTEGER', 'mediumint': 'INTEGER', 'int': 'INTEGER',
    'integer': 'INTEGER', 'bigint': 'INTEGER',
    'float': 'REAL', 'double': 'REAL', 'decimal': 'REAL',
    'char': 'TEXT', 'varchar': 'TEXT', 'tinytext': 'TEXT', 'text': 'TEXT', 'mediumtext': 'TEXT',
    'longtext': 'TEXT', 'datetime': 'TEXT', 'date': 'TEXT', 'timestamp': 'TEXT',
    'blob': 'BLOB', 'tinyblob': 'BLOB', 'mediumblob': 'BLOB', 'longblob': 'BLOB',
    'binary': 'BLOB', 'varbinary': 'BLOB',
}

_CREATE_RE = re.compile(r'CREATE TABLE `(\w+)` \((.*?)\n\)[^;]*;', re.S)
_ALTER_RE = re.compile(r'ALTER TABLE `(\w+)`\s+(.*?);', re.S)
_COLUMN_RE = re.compile(r'`(\w+)`\s+(\w+)(?:\(\d+(?:,\d+)?\))?(.*)')
_DEFAULT_RE = re.compile(r"DEFAULT\s+('(?:[^']|'')*'|\S+)", re.I)
_PRIMARY_RE = re.compile(r'ADD PRIMARY KEY \(([^)]*)\)')
_UNIQUE_RE = re.compile(r'ADD UNIQUE KEY `(\w+)` \(([^)]*)\)')
_KEY_RE = re.compile(r'ADD KEY `(\w+)` \(([^)]*)\)')
_AUTO_RE = re.compile(r'MODIFY `(\w+)`[^,]*AUTO_INCREMENT')
_FOREIGN_RE = re.compile(r'FOREIGN KEY \(([^)]*)\) REFERENCES `(\w+)` \(([^)]*)\)((?: ON (?:DELETE|UPDATE) \w+)*)')


@dataclass
class Column:
    name: str
    sqlite_type: str
    not_null: bool
    default: str | None


@dataclass
class Table:
    name: str
    columns: list[Column]
    primary_key: list[str] = field(default_factory=list)
    auto_increment: set[str] = field(default_factory=set)
    unique_keys: list[list[str]] = field(default_factory=list)
    keys: list[tuple[str, list[str]]] = field(default_factory=list)
    foreign_keys: list[tuple[list[str], str, list[str], str]] = field(default_factory=list)


def _names(column_list: str) -> list[str]:
    """`a`,`b`(10) -> [a, b]; prefix lengths of MySQL index columns are dropped."""
    return [re.sub(r'\(\d+\)', '', part).strip().strip('`') for part in column_list.split(',')]


def _parse_column(line: str) -> Column:
    match = _COLUMN_RE.match(line.strip().rstrip(','))
    if match is None:
        raise ValueError(f'Cannot parse column definition: {line!r}')
    name, mysql_type, rest = match.groups()
    sqlite_type = TYPE_AFFINITY.get(mysql_type.lower())
    if sqlite_type is None:
        raise ValueError(f'No SQLite type for MySQL type {mysql_type!r} (column {name})')
    default_match = _DEFAULT_RE.search(rest)
    default = default_match.group(1) if default_match is not None else None
    if default is not None and default.upper() == 'NULL':
        default = None
    return Column(name, sqlite_type, 'NOT NULL' in rest.upper(), default)


def parse_mysql_schema(text: str) -> list[Table]:
    """The tables of a phpMyAdmin dump, in dump order."""
    # Comments first: the dump's German section headers contain backticked table names.
    text = '\n'.join(line for line in text.splitlines() if not line.lstrip().startswith('--'))
    tables: dict[str, Table] = {}
    for name, body in _CREATE_RE.findall(text):
        columns = [_parse_column(line) for line in body.splitlines() if line.strip()]
        tables[name] = Table(name, columns)

    for name, body in _ALTER_RE.findall(text):
        table = tables.get(name)
        if table is None:
            raise ValueError(f'ALTER TABLE of a table the dump does not create: {name}')
        if (match := _PRIMARY_RE.search(body)) is not None:
            table.primary_key = _names(match.group(1))
        for key_name, column_list in _UNIQUE_RE.findall(body):
            table.unique_keys.append(_names(column_list))
        for key_name, column_list in _KEY_RE.findall(body):
            table.keys.append((key_name, _names(column_list)))
        table.auto_increment.update(_AUTO_RE.findall(body))
        for own, ref_table, ref_columns, actions in _FOREIGN_RE.findall(body):
            table.foreign_keys.append((_names(own), ref_table, _names(ref_columns), actions.strip()))
    return list(tables.values())


def _column_sql(column: Column, table: Table) -> str:
    if table.primary_key == [column.name] and column.sqlite_type == 'INTEGER':
        auto = ' AUTOINCREMENT' if column.name in table.auto_increment else ''
        return f'  {column.name} INTEGER PRIMARY KEY{auto}'
    parts = [f'  {column.name} {column.sqlite_type}']
    if column.not_null:
        parts.append('NOT NULL')
    if column.default is not None:
        parts.append(f'DEFAULT {column.default}')
    return ' '.join(parts)


def table_sql(table: Table) -> list[str]:
    """CREATE TABLE and CREATE INDEX statements of one table."""
    lines = [_column_sql(column, table) for column in table.columns]
    inline_primary_key = len(table.primary_key) == 1 and any(
        column.name == table.primary_key[0] and column.sqlite_type == 'INTEGER' for column in table.columns)
    if table.primary_key and not inline_primary_key:
        lines.append(f'  PRIMARY KEY ({", ".join(table.primary_key)})')
    for unique_columns in table.unique_keys:
        lines.append(f'  UNIQUE ({", ".join(unique_columns)})')
    for own, ref_table, ref_columns, actions in table.foreign_keys:
        action_sql = f' {actions}' if actions else ''
        lines.append(f'  FOREIGN KEY ({", ".join(own)}) REFERENCES {ref_table} ({", ".join(ref_columns)}){action_sql}')
    statements = [f'CREATE TABLE {table.name} (\n' + ',\n'.join(lines) + '\n);']
    for key_name, key_columns in table.keys:
        statements.append(f'CREATE INDEX {table.name}__{key_name} ON {table.name} ({", ".join(key_columns)});')
    return statements


def translate(mysql_text: str) -> str:
    """The SQLite script of a MySQL dump."""
    statements = []
    for table in parse_mysql_schema(mysql_text):
        statements.extend(table_sql(table))
    return '\n\n'.join(statements) + '\n'


def sqlite_schema(mysql_path: str | None = None) -> str:
    """The SQLite script of the packaged MySQL schema (or of the dump at mysql_path)."""
    if mysql_path is None:
        from structman.settings import STRUCTMAN_DB_SQL
        mysql_path = STRUCTMAN_DB_SQL
    opener = gzip.open if mysql_path.endswith('.gz') else open
    with opener(mysql_path, 'rt') as f:
        return translate(f.read())


if __name__ == '__main__':
    sys.stdout.write(sqlite_schema(sys.argv[1] if len(sys.argv) > 1 else None))
