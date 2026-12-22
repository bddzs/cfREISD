FROM debian:bookworm-slim AS build
RUN apt-get update && apt-get install -y --no-install-recommends g++ zlib1g-dev
COPY map/exact_map.cpp /src/exact_map.cpp
RUN g++ -O3 -std=c++17 /src/exact_map.cpp -lz -o /exactmap
FROM python:3.12-slim-bookworm
RUN pip install --no-cache-dir pysam==0.23.3 PyYAML==6.0.2 && useradd --uid 10001 --create-home cfreisd && mkdir -p /var/lib/cfreisd && chown cfreisd:cfreisd /var/lib/cfreisd
WORKDIR /srv/cfreisd
COPY public public
COPY web web
COPY operator operator
COPY map map
COPY tools tools
COPY cloud cloud
COPY checks checks
COPY --from=build /exactmap map/exactmap
ENV CFREISD_DATA=/var/lib/cfreisd CFREISD_PORT=8898 PYTHONDONTWRITEBYTECODE=1
USER cfreisd
CMD ["python","cloud/server.py"]
