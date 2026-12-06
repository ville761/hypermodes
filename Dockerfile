# Multi-stage Dockerfile for deploying the Hypermodes GUI & Fortran solver on Google Cloud Run
# (and any OCI container platform, e.g., Cloudflare Containers or Docker).

FROM debian:bookworm-slim AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
      gfortran \
      make \
      libopenblas-dev \
      liblapack-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build

COPY Makefile ./
COPY src/ ./src/

RUN printf '%s\n' \
    'FC = gfortran' \
    'OPT = -cpp -funroll-all-loops -O3 -ffree-line-length-none -fopenmp -DMPI=0 -ffpe-summary=invalid,zero,overflow' \
    'ARCH = ar' \
    'ARCHFLAGS = cr' \
    'RANLIB = ranlib' \
    'LDFLAGS = -fopenmp' \
    'LIBS = -llapack -lopenblas' \
    'MODS =' \
    > make.inc \
 && make \
 && ./hypermodes --help

FROM python:3.12-slim-bookworm AS runtime

RUN apt-get update && apt-get install -y --no-install-recommends \
      libgfortran5 \
      libgomp1 \
      libopenblas0 \
      liblapack3 \
    && rm -rf /var/lib/apt/lists/*

RUN useradd --create-home --shell /usr/sbin/nologin appuser

WORKDIR /app

COPY --from=builder /build/hypermodes /app/hypermodes
COPY gui/ /app/gui/
COPY scripts/spectral_determinant.py /app/scripts/spectral_determinant.py
COPY examples/ /app/examples/

RUN mkdir -p /app/.gui_runs \
 && chown -R appuser:appuser /app

# Keep OpenBLAS single-threaded so it does not oversubscribe hypermodes' OpenMP threads.
ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    OPENBLAS_NUM_THREADS=1 \
    HYPERMODES_CLOUD_MODE=1 \
    PORT=8080

USER appuser

EXPOSE 8080

# Exec-form CMD forwards SIGTERM directly to server.py, which reads $PORT dynamically.
CMD ["python3", "-B", "gui/server.py", "--host", "0.0.0.0", "--no-browser", "--cloud"]
