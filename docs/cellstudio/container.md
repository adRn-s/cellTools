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
on a command line (see "Site setup").

## Build

```sh
podman build --build-context umapx=../umapx -t cellstudio .   # docker buildx build works too
```

`umapx` is the checkout of the umapx crate (private repo, expected at `../umapx`; compose passes it
as `additional_contexts`). Its binary lands in `/usr/local/bin/umapx`, where the umap stage finds it.

The first build compiles all Rust binaries (several minutes); manifests are copied first, so a
change to `rust/src` or to Python code reuses the dependency layer. Targets: `runtime` (default) and
`dev` (editable install). The documentation is baked into the image (`/docs/` serves it; the
interactive OpenAPI UI is at `/api/docs`): the `Containerfile` copies `README.md` and `docs/`, and
`.containerignore` must let `docs/doublet_tools.md`, `docs/cellstudio` and `docs/benchmarks` through.
Measured on deep19 (2026-12-15, Rust layers cached, `--target dev`): 1 min 27 s, image 1.65 GB (before umapx).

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

### Site setup: deep19, `cell.omics.dev` (latest master, behind tinyauth)

Chain: browser, Fly gateway `gwy` (Caddy plus tinyauth forward-auth), tailnet, rootless quadlet on
deep19. The deploy files live in the `flights` repo (`cellstudio/`: the quadlet, `deploy.sh` and
`cellstudio-deploy.service`). Prod serves a release directory built from master, not the checkout itself:
agents and edits in worktrees never reach it, and it changes only when master moves and nobody uses the app.

1. **Image.** `podman build --build-context umapx=../umapx --target dev -t cellstudio:dev .` in this repo (master). Measured 2026-12-15:
   1 min 27 s with the Rust layers cached, image 1.65 GB. The service keeps running on the old image until
   `systemctl --user restart cellstudio`, which took 2 min 15 s here (rootless uid remap) and drops a running job.
2. **Quadlet.** Copy `flights/cellstudio/quadlet/cellstudio.container` (a copy, not a symlink) to
   `~/.config/containers/systemd/`, then `systemctl --user daemon-reload` and
   `systemctl --user start cellstudio`. The first start can take minutes (rootless uid remap).
   - Runs as uid 10001 with `UserNS=keep-id:uid=10001,gid=10001`, so files in `/work` belong to the
     host user.
   - `PublishPort=100.64.0.12:8088:8765`: only the tailnet address, never `0.0.0.0`.
   - `EnvironmentFile=%h/.config/containers/systemd/cellstudio.env` (mode 600, not in git) holds
     `CELLSTUDIO_PROXY_TOKEN=<random>` (`openssl rand -hex 32`). With it set, the app answers 401 to
     every request without the matching `X-Proxy-Token` header, so the tailnet address alone is useless.
   - Mounts: the live release `~/cellstudio-release/current/{src,docs,bin}` read-only at `/app/src`,
     `/app/docs` and `/opt/bin` (with `CELLTOOLS_BIN_DIR=/opt/bin`, so the Rust binaries and `umapx` come from
     the release, not the image), `data` read-only, `/work` read-write under `/scratch/local/nano/cellstudio-work/dev`.
     No `--dev`: nothing reloads; a deploy restarts the unit.
   - Result cache: on by default, in `/work/cache` (the path is `<outdir>/cache`, fixed), limit 10 GB
     (`--cache-size GB`, 0 = off; see [cache.md](cache.md)). Left at the default here: a full chain is about
     450 MB, so 10 GB keeps about 20 chains, and `/work` has terabytes free. The first run after the
     update turns the stores in `/work` into symlinks into `cache/`.
   - Limits: `--memory=64g --memory-swap=64g --pids-limit=4096`. No `--cpus`: the user cgroup
     delegates only the `memory` and `pids` controllers, so crun refuses it. The CPU cap is
     `--threads 16` on the command line (soft cap per tool run; `settings.threads` defaults to 16 and is editable in the UI).
3. **Headscale ACL.** Add port `8088` to the `gw@` to `deep19:` rule in
   `flights/headscale/policy.hujson` and apply it on `hscl`. Without it the gateway returns 502.
4. **tinyauth.** Nothing to add: any tinyauth user, including `guest`, may open the app, because `fly.toml` has no
   `TINYAUTH_APPS_CELL_*` entry. To block `guest` again, add `TINYAUTH_APPS_CELL_CONFIG_DOMAIN="cell.omics.dev"` and
   `TINYAUTH_APPS_CELL_USERS_BLOCK="guest"` to `flights/tinyauth/fly.toml` and redeploy `tny`.
   The app has no login of its own: whoever gets in can run the tools and read the mounted data.
5. **Gateway.** Set the same value as a Fly secret, from stdin so it never lands in argv or shell
   history: `flyctl secrets import -a gwy` (restarts gwy, 30-60 s of 502 on every host). Then add an
   `http://cell.omics.dev` block to `flights/gateway/Caddyfile` with `import tinyauth_forwarder` and
   `reverse_proxy 100.64.0.12:8088` with `flush_interval -1` (no buffering of the SSE streams) and
   `header_up X-Proxy-Token {env.CELLSTUDIO_PROXY_TOKEN}`, then run `gateway/deploy.sh`.
6. **DNS and certificate.** Explicit `A` and `AAAA` records for `cell` (same addresses as the other
   hosts), because `*.omics.dev` is a parking CNAME. There is no wildcard certificate on `gwy`:
   run `flyctl certs create cell.omics.dev -a gwy`.
7. **Check.** An unauthenticated `GET https://cell.omics.dev/` and `/api/workflow` must return 401
   or a redirect to `auth.omics.dev`, never app content.
   From deep19, `curl http://100.64.0.12:8088/api/workflow` (around the gateway) must return 401, also
   for `/docs/README.md` and `/api/docs`. With the header `X-Proxy-Token` they return 200.

8. **Deploy.** `flights/cellstudio/deploy.sh`, run by `cellstudio-deploy.service` (user oneshot). The global
   git hook `~/.config/git/hooks/reference-transaction` starts it (`--no-block`) whenever `refs/heads/master`
   of `~/bioinfo/scdeeptools` moves: merge, fast-forward, pull or rebase, from any worktree. Steps:
   - Build `~/cellstudio-release/<sha>/{src,docs,bin}` from `git archive <sha>`: `cargo build --release`
     (shared target dir, so builds are incremental) plus `umapx` from the committed HEAD of `~/bioinfo/umapx`.
     `src/cellTools/BUILD` holds the build id that the header, `/api/session` and `/api/activity` show.
   - Smoke test: every `*-rs --help`, then a short pytest subset against these binaries. A failure keeps the
     live release and sends an ntfy alert.
   - Rebuild the image only when `pyproject.toml`, `uv.lock` or the `Containerfile` changed against the live release.
   - Wait until `GET /api/activity` reports no running job and no active session (a session is active for
     20 min after its last page load or write; an open idle tab does not count). If master moves meanwhile,
     the newer sha replaces the pending one.
   - Swap the `current` symlink, restart `cellstudio`, check the 401/200 probes; roll back if they fail.
     The last 3 releases are kept.

Day to day:

```sh
podman logs -f cellstudio                    # app logs
tail -f ~/.cache/cellstudio-deploy.log       # deploy log
systemctl --user start cellstudio-deploy     # deploy master by hand (no-op when it is already live)
readlink ~/cellstudio-release/current        # live sha
# roll back by hand: point `current` at an older release dir, then restart
ln -sfn <sha> ~/cellstudio-release/current && systemctl --user restart cellstudio
```

## Podman on deep19

Bind to one address; with a quadlet or `podman run`:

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
