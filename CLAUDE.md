# MD Analysis Suite

Tkinter GUI that analyses finished GROMACS runs and drives gmx_MMPBSA. Analysis engines are
standalone `.py` scripts, registered in `PIPELINE_STEPS` / `SUPPORT_FILES` in
`md_analysis_suite_win.py` and run in-process by `runpy.run_path` with the run folder as cwd.
`build.py pack` embeds them into `EMBEDDED_ENGINES`; `build.py exe` builds the PyInstaller binary.

## Query the knowledge graph before reading files

A graphify knowledge graph of this repo lives in `graphify-out/` (gitignored, so it is local
only). **Use it instead of opening whole files.** A lookup costs tens of tokens; reading
`md_analysis_suite_win.py` costs ~15,000.

Run these from the repo root:

| Command | Answers |
|---|---|
| `graphify def NAME` | where NAME is defined (`file:line`) |
| `graphify callers NAME` | every call site into NAME |
| `graphify callees NAME` | what NAME calls |
| `graphify callers NAME --depth 3` | what breaks if NAME changes |
| `graphify chain FROM TO` | the call path between two functions |
| `graphify importers FILE` | files importing it |
| `graphify outline FILE` | a file's symbols with line numbers |
| `graphify query "..."` | broad "how does feature X span files" questions |

Then read only the lines those commands point at. Use `rg` for literal strings, config values
and comments — the graph holds symbols, not text.

If `graphify-out/graph.json` is missing (fresh clone), rebuild it with `/graphify .` — this repo
is code plus one README, so extraction is AST-only and costs nothing.

## Keep the graph honest

The graph is a snapshot. After changing code run `graphify update` — AST re-extraction is
deterministic and free, so there is no reason to work against a stale graph.

`callers` cross-checks itself with ripgrep and will say `rg cross-check skipped` if ripgrep is
not installed; without it, call sites the AST could not resolve are silently missing.
