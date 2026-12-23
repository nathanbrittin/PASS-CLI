-- The only table: how often each allowed value was reported on each UTC day.
CREATE TABLE IF NOT EXISTS counters (
  day   TEXT    NOT NULL,
  field TEXT    NOT NULL,
  value TEXT    NOT NULL,
  n     INTEGER NOT NULL,
  PRIMARY KEY (day, field, value)
) WITHOUT ROWID;
