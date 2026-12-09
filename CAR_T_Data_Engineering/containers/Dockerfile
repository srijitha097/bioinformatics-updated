FROM python:3.11-slim-bookworm
ENV PYTHONUNBUFFERED=1 \
    NUMBA_CACHE_DIR=/tmp/cart-numba \
    MPLCONFIGDIR=/tmp/cart-matplotlib \
    MPLBACKEND=Agg
RUN apt-get update \
    && apt-get install --no-install-recommends -y libgomp1 procps \
    && rm -rf /var/lib/apt/lists/*
COPY provenance/python_versions.txt /tmp/cart-requirements.txt
RUN python -m pip install --no-cache-dir -r /tmp/cart-requirements.txt
WORKDIR /project
