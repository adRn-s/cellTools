# Vendored libraries

Downloaded once, committed, never fetched at run time (the app works offline). No Node or build
step is needed to install or run cellStudio.

| file | library | version | source |
|---|---|---|---|
| `htm-preact-standalone-3.1.1.module.js` | htm 3.1.1 with Preact and Preact hooks bundled (`htm/preact/standalone.module.js`) | htm 3.1.1 | https://cdnjs.cloudflare.com/ajax/libs/htm/3.1.1/preact/standalone.module.js |

To update, download the new exact version from cdnjs, change the file name and `../js/vendor.js`.
The plots are hand-written canvas code (no plotting library).
