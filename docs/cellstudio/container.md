# cellStudio in a container

The image holds the Rust binaries (`/usr/local/bin/*-rs`, found through `PATH` by
`cellTools._bin.find_binary`) and `cellTools[ui,umap]`. It runs as the non-root user `studio`
(uid 10001). Convention: inputs under `/data` (mount read-only), outputs under `/work`.

## Security: read this first

cellStudio has **no login of its own**: whoever can reach the port can run the tools and read files as
the container user. The image binds `0.0.0.0` *inside* the container (`CELLSTUDIO_ALLOW_REMOTE=1`
silences the non-loopback warning there), so what is exposed is decided only by how you publish the
port. Publish to `127.0.0.1` (the default in `compose.yaml`). Publishing beyond loopback is the
operator's decision; if you do, put an authenticating proxy in front.

Optional shared secret: with `CELLSTUDIO_PROXY_TOKEN` set in the container, every request (API, static
files, `/docs/`, SSE) without the header `X-Proxy-Token: <value>` gets 401. The proxy adds the header, so
the published port is useless without the proxy. Set it through an `EnvironmentFile`, never as `-e VALUE`
on a command line.

## Build

```sh
podman build --build-context umapx=../umapx -t cellstudio .   # docker buildx build works too
```

`umapx` is the checkout of the umapx crate (its own repository https://github.com/omics-dev/umapx, expected at `../umapx`; compose passes it
as `additional_contexts`). Its binary lands in `/usr/local/bin/umapx`, where the umap stage finds it.

The first build compiles all Rust binaries (several minutes); manifests are copied first, so a
change to `rust/src` or to Python code reuses the dependency layer. Targets: `runtime` (default) and
`dev` (editable install). The documentation is baked into the image (`/docs/` serves it; the
interactive OpenAPI UI is at `/api/docs`): the `Containerfile` copies `README.md` and `docs/`, and
`.containerignore` must let `docs/doublet_tools.md`, `docs/cellstudio` and `docs/benchmarks` through.

## Run

```sh
mkdir -p work
podman run --rm --name studio -p 127.0.0.1:8765:8765 \
  --userns=keep-id:uid=10001,gid=10001 \
  -v /path/to/inputdir:/data:ro -v "$PWD/work:/work" \
  cellstudio --input /data/filtered_feature_bc_matrix.h5 --outdir /work \
  --host 0.0.0.0 --port 8765 --no-browser
```

Open <http://127.0.0.1:8765/>. `--userns=keep-id` (podman rootless) makes files in `./work` yours; with
docker use `--user "$(id -u):$(id -g)"` instead. The default `CMD` already carries the host, port,
`--no-browser` and `/data/filtered_feature_bc_matrix.h5`, so mounting the matrix under that name is
enough. Mouse data: set `qc.mt_prefix` to `mt-` in the QC form.

With compose (`podman compose` or `podman-compose`), after putting the matrix at
`./data/filtered_feature_bc_matrix.h5`:

```sh
podman compose up --build studio      # http://127.0.0.1:8765
```

| Path | Meaning |
|---|---|
| `/data` | inputs, mount read-only |
| `/work` | outputs, stage stores and `workflow.yaml` autosave |
| port 8765 | HTTP and SSE (no websocket) |

## Dev mode (live reload)

```sh
podman compose up --build dev         # http://127.0.0.1:8766, ./src mounted at /app/src
```

`cellStudio --dev` (the `dev` target installs the package editable, so `/app/src` is what is served):

- static files are served from the source dir with `Cache-Control: no-store`;
- `/api/dev/events` (SSE, polls mtimes every 300 ms) tells the page to reload when anything under
  `static/` changes; `js/dev-reload.js` is injected into `index.html` only in dev mode;
- when a `.py` file under `cellTools/ui` or `cellTools/workflow` changes, the server process is
  restarted and the page reloads once it is back. A running job dies with the restart.

Not covered: changes to other Python modules (`cellTools/*.py` wrappers) and to Rust code; rebuild
the image for those.

## Behind a reverse proxy

cellStudio itself has no auth: the proxy must be the only way in, and must authenticate. Forward
plain HTTP **and** server-sent events (`/api/jobs/*/events`; responses carry
`X-Accel-Buffering: no` and `Cache-Control: no-cache`, but turn proxy buffering off for them if it
is on). No websocket is needed. The upstream is the container's port 8765. Publish the container
only to the proxy's network (or `127.0.0.1` if the proxy runs on the host), never `0.0.0.0` on the
host. Frontend requests use root-relative `/api/...`, so serve cellStudio at the root of its own
(sub)domain, not under a path prefix.

Site-specific deployment: not in this repo.

## Podman: bind to one address

With a quadlet or `podman run`:

```ini
PublishPort=<ip>:8765:8765
```

(`podman run -p <ip>:8765:8765`). Never `0.0.0.0`. Use `127.0.0.1` unless a proxy on another
address needs it.

## Updating

```sh
git pull && podman build --build-context umapx=../umapx -t cellstudio .
podman compose up -d --force-recreate studio
```

Work and `workflow.yaml` live in `./work`, so a new image resumes where the old left off.

## Not covered

No login or TLS of its own (only the optional `X-Proxy-Token` check), no multi-user sessions, no GPU, no ATAC tools tested in the image (the
binaries are built, the UI drives RNA), no image registry publishing.
