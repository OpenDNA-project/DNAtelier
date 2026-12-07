-- One row per UTC day and version: n pings.
CREATE TABLE IF NOT EXISTS pings (
  day TEXT NOT NULL,
  version TEXT NOT NULL,
  n INTEGER NOT NULL,
  PRIMARY KEY (day, version)
);
