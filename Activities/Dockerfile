# Build : docker build -t panel-coverage:1.0.0 .
# Run   : docker run --rm -v "$PWD":/work -w /work panel-coverage:1.0.0 \
#           --depth data/S1.depth.tsv --targets data/panel.bed --out results/S1
# Pin the base image by digest in production (python:3.12-slim@sha256:...).
FROM python:3.12-slim
LABEL org.opencontainers.image.title="panel-coverage" org.opencontainers.image.version="1.0.0"
RUN pip install --no-cache-dir pandas==2.2.3 pytest==8.3.4
COPY panel_coverage.py test_panel_coverage.py /opt/tool/
RUN cd /opt/tool && python -m pytest -q test_panel_coverage.py
ENTRYPOINT ["python", "/opt/tool/panel_coverage.py"]
