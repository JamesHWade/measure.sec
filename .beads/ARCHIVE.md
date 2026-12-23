# measure.sec tracker archive

`measure.sec` tracked work in Beads until December 2026 and now uses
[GitHub Issues](https://github.com/JamesHWade/measure.sec/issues). This
branch keeps the old records and their Git history. Nothing reads it.

`issues.jsonl` holds 54 issues, one JSON object per line, sorted by ID.
All 54 are closed.

| Records | Source |
| ---: | --- |
| 12 | The `beads-sync` branch at `06ff329`, copied byte for byte |
| 42 | A local SQLite database. These had never been committed. |

Eight issues appeared in both places. The sync-branch copy is newer and
is the one kept. It closes `measure.sec-rb2` and `measure.sec-vew`, which
the database still listed as open. The `integral` method in
`step_sec_broad_standard()` and `step_sec_peaks_deconvolve()` are both in
the package.

`events.jsonl` holds the 147 changes recorded in the database, from
2026-01-02 to 2026-01-07 UTC, covering 50 issues. The four later issues,
`measure.sec-93` to `measure.sec-96`, have no event log. Their history is
the Git log of this branch.

Issue IDs, titles, descriptions, status, priority, type, authors, dates,
closing reasons, ten dependencies and one comment are preserved. The
export leaves out the database's internal content hashes and its
source-repository column, which was `.` throughout.

Find an issue named in an old commit message:

```sh
grep '"id":"measure.sec-1vr"' .beads/issues.jsonl | jq .
```
