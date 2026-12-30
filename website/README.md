# FloeCast static atlas

The website has no frontend build dependencies, backend, remote tiles, web fonts or runtime API keys. The release tree is generated from the completed hindcast and uses only project-relative resource URLs. It is designed for the `/floecast/` project prefix; Open Graph metadata uses the repository's canonical public URL.

## Build and preview

From the repository root, with `pyproj` installed in the project environment and the study outputs and technical report generated:

```sh
uv run --no-sync python scripts/build_website.py --require-report --output build/site/floecast
uv run --no-sync python -m http.server --bind 127.0.0.1 --directory build/site 8000
```

Open `http://127.0.0.1:8000/floecast/`. Serve the **contents** of `build/site/floecast` as the project Pages artifact. The output directory must be new; use a fresh destination for every candidate and keep QA evidence out of the uploaded artifact. Optional inputs: `--results`, `--report`, `--observations-qc` and `--uncertainty`. `--pending` is an explicitly non-deployable local preview with no research results. The builder refuses marked fixtures and verifies release CSVs against the run's output digests. It does not run the hindcasts or compile the report.

The report build receipt must accompany the PDF and match its bytes and study inputs. Basemap-only `--pending` ignores any report and cannot be combined with `--require-report`. The build copies the full software licence in addition to data and map attribution. A replay on a different UTC day may yield a different downloadable ZIP checksum because its OSI SAF source manifest records the access date; compare scientific result arrays and pinned source bytes separately from access-time metadata.

## Publication checks

The `gh-pages` branch contains the static files at its root. Under branch-based Pages, GitHub deploys that branch automatically. A green test run on `main` does not verify the deployed website.

The manual **Verify and publish atlas** workflow on `main` takes the full reviewed `gh-pages` commit ID. With `publish` off it compares the site to the corresponding source, report and media, then packages the checked tree without changing the live site. Both runner choices are standard hosted images. To deploy through the workflow instead of the branch, first select **GitHub Actions** as the Pages source and check that the `github-pages` environment allows the `main` branch. Keep deployment restricted to the intended branch. Only then run with `publish` on. Verify the public URL and report bytes after deployment.

## Evidence contract

- `assets/atlas.json`: bundled Natural Earth land, coast, graticule and label geometry in EPSG:3413 screen-oriented projected kilometres. The two original public-domain archives in `cartography/` are checksum-pinned and only used at build time. Ground scale is corrected at map centre using the WGS 84 polar stereographic local projection factor. Map lines use equal map scales; verification errors come from WGS 84 geodesics, not from distances measured on the map.
- `data/research.json`: cases available in the explorer, campaign and QC counts, horizons, model metrics, selected case criteria, uncertainty summaries and optional post-hoc satellite audit.
- `data/tracks/{asset}.json`: case-local hourly arrays, ordered by lead index, with field order in `track_columns`. Missing forcing/skipped quantities are JSON null. Paired official endpoints are stored separately. Optional dynamic ensembles and p90 geodesic radial regions only appear on supported cases and lead times. The map does not invent ocean current data or paint a continuous ice-concentration field.
- `data/distributions/{split}.json`: matched endpoint values loaded only for a distribution or scatter plot; entries contain endpoint error, observed net speed, predicted net speed and signed heading error. No unavailable headings are interpolated.
- `data/floecast-results.zip`: audited derived CSVs and a checksum inventory. Dataset credits and reuse conditions are in `ATTRIBUTION.txt`. The archive does not contain private source paths, or raw forcing or GPS files.
- `assets/drift-preview.mp4` and `.png`: a silent, user-started clip and first-frame poster from the same held-out buoy shown in the README animation. `make preview-media` regenerates these assets from the completed trajectories using FFmpeg with `libx264`. Ordinary site builds copy the bundled assets and do not need FFmpeg.

## Browser acceptance

The browser harness checks first paint, keyboard navigation, case and model changes, map pan/zoom, playback/scrubbing, uncertainty toggles, comparison metrics, relative links, downloads and an independent numerical inverse check of drawn SVG vertices. It starts and stops a temporary loopback server at `/floecast/` unless `FLOECAST_URL` points to a deployed equivalent. It runs the four desktop-Chromium responsive viewport sizes specified for the atlas; this is not physical mobile-device testing.

With a local Node/Playwright installation (or an explicit module path):

```sh
PLAYWRIGHT_MODULE=/path/to/playwright \
  node scripts/accept_website.cjs build/site/floecast build/site/evidence results
```

`CHROMIUM_EXECUTABLE` may select a local installed browser. Screenshots and `acceptance.json` are placed in the evidence directory, outside the site tree. If the public URL changes, update the canonical Open Graph URLs in `index.html` before staging.
