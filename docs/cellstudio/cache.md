# cellStudio result cache

Going back to a value you already tried (resolution 0.4, then 0.8, then 0.4 again) loads the stored
result instead of running the tool again. This page is the design and the as-built behaviour.

## Design

**Where.** `<outdir>/cache/<phase>-<key>/`, one directory per computed result. `<key>` is 20 hex
characters. The sweep of the Explore button is stored as `explore-<key>`.

**What is stored.** What the phase wrote: the store directory (`02_features.zarr`), its sidecars
(`*.decisions.json`, `*.tsv`, `*.zarr` siblings) and `entry.json`, the manifest (file list, file count,
bytes, creation time). The manifest is written last.

**Symlinks, no copy.** After a successful run the outputs are moved into the entry (`rename`, instant) and
relative symlinks put them back where the phase expects them (`<outdir>/05_cluster.zarr`). A hit only
re-creates the symlinks. Nothing is copied, so a result costs no extra disk while it is shown, and a hit
takes milliseconds whatever the store size. Where the file system refuses symlinks (FAT, some SMB mounts)
the entry is copied instead; hits then cost one copy.

Because a tool that edits a store in place (`cellNeighbors`, `cellCluster`) would write through a symlink
into the entry, the visible links are removed before any tool runs (`detach`), and the stage that copies
the previous store uses `cp -rL`. The exported script and the saved workflow file are unchanged: the
script still uses `rm -rf` and `cp -r`.

**Key.** sha256 of: the phase name, the phase's `params_hash` (parameters, `auto` as written, and the
hashes of the upstream phases), the identity of the input (its sha256 when taken, else size and mtime,
never its path), the cellTools version, the umap-learn version (UMAP with that engine only), and a stamp of the Rust tool
binaries (size and mtime of each `<tool>-rs`, and of `umapx` for the umapx engine, found through `CELLTOOLS_BIN_DIR` or `PATH`). A rebuilt tool
therefore never serves an older result. The sweep key uses the graph hash, the explore parameters and the
seed. The markers `params_hash` includes the sha256 and size of the metadata file (a file parameter), so a content
change misses the cache and a touch does not.

`threads` is not in the key. The assumption is that results do not depend on it. If a tool turns out to
give different output for different thread counts, add it to `key()`.

**Only with a current upstream.** If an upstream phase is stale the key would not identify the result, so
that run is not cached and is not looked up.

**Markers.** The markers entry holds three files: `06_markers.tsv`, its `06_markers.csv` sibling (listed as
an extra output of the stage) and `06_markers.cellMarkers.decisions.json`. The TSV and CSV are the table
as written, and the decisions file is the stage's sidecar. A hit re-creates the links to all three. The key
includes the contrast list as given, so a different contrast order is a different result. `threads` is not
in the key, as for the other phases.

**Never serve a damaged entry.** An entry is built in `cache/.tmp-*` and renamed into place only when
complete. A lookup checks the manifest, the file names, the file count and the byte size, and deletes an
entry that fails. A run that was killed leaves only a `.tmp-*` directory, which the next run removes.

**A hit is a run.** It logs `cache hit: <key> (computed <time>)`, reads the cached `decisions.json`, and
calls `mark_run` with the `resolved` values from it. The stored run record, `tool_versions` and the
warnings are the same as after a recomputation.

**Eviction.** Least recently used first (the manifest mtime is touched on every lookup), once the cache is
over `--cache-size` GB. Entries that a visible symlink points into are never evicted, so the cache can
exceed the limit by the size of the results being shown. `--cache-size 0` turns the cache off.

**Clear cache.** The button on the Input screen (`POST /api/cache/clear`) first replaces the visible links
by plain copies of what they point to, then deletes every entry. It is refused while a job runs.

## Interface

| Where | What |
|---|---|
| `cellStudio --cache-size GB` | limit in GB (default 10, 0 = off) |
| `GET /api/workflow` | key `cache`: `{enabled, limit_bytes, entries, bytes, in_use_bytes, hit}`; `hit` maps each phase with a store, and `explore`, to whether a result for the present parameters is stored |
| `POST /api/cache/clear` | returns the workflow state; 409 while a job runs |
| Run button | reads **Load cached result** when `hit[phase]` is true and the phase is not current |
| Explore button | reads **Load cached sweep** when `hit.explore` is true |
| Input screen | card with size, number of results, size shown now, limit, and **Clear cache** |

The mock server reports the same keys. Its `hit` is true for parameters that it has already "run", and its
sizes are made up.

## Known limits

- The first run of a value is as slow as before. The cache only helps a repeat.
- A result is reused only when its upstream is current. After changing an upstream phase, run the chain
  once; every phase on that chain then hits when you come back to it.
- Moving the `--outdir` is fine (links are relative). Moving only `cache/` is not.
- Cached stores are shared by the visible stores. Do not edit a visible store by hand while it is cached;
  the edit changes the cached result, and the manifest byte check then deletes the entry at the next lookup.
