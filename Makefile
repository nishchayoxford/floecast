SHELL := /bin/sh
UV ?= uv
PY = $(UV) run --no-sync python
THREADS = OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
SITE_OUT ?= build/site/floecast

.PHONY: install test demo fetch hindcast satellite uncertainty model-replay reproduce report website preview-media

install:
	$(UV) sync --locked --extra test --extra figures --extra satellite

test: install
	$(THREADS) $(PY) -m pytest -q tests reports/test_report_build.py

demo: install
	$(THREADS) $(PY) -m floecast.demo

fetch: install
	$(PY) -m floecast.observations --download
	$(PY) scripts/acquire_era5.py --execute

hindcast:
	$(THREADS) $(PY) -W error -m floecast.experiment

satellite:
	$(THREADS) $(PY) -m floecast.satellite

model-replay: fetch
	$(MAKE) hindcast satellite

uncertainty:
	$(THREADS) $(PY) -m floecast.uncertainty

report:
	$(THREADS) $(PY) scripts/build_report.py

website:
	$(PY) scripts/build_website.py --require-report --output "$(SITE_OUT)"

preview-media:
	$(PY) scripts/preview_animation.py
	ffmpeg -loglevel error -y -ignore_loop 1 -i docs/assets/drift-preview.gif -vf 'setpts=3*PTS,fps=25,tpad=stop_mode=clone:stop_duration=1' -map_metadata -1 -an -c:v libx264 -pix_fmt yuv420p -movflags +faststart docs/assets/drift-preview.mp4
	ffmpeg -loglevel error -y -ignore_loop 1 -i docs/assets/drift-preview.gif -frames:v 1 -update 1 docs/assets/drift-preview.png

reproduce: model-replay
	$(MAKE) uncertainty
	$(MAKE) report
	$(MAKE) website
