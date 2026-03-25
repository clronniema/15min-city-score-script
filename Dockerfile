FROM python:3.11-slim

# Install system dependencies for GDAL/Fiona/spatial libs
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    gdal-bin \
    libgdal-dev \
    libgeos-dev \
    libproj-dev \
    libspatialindex-dev \
    && rm -rf /var/lib/apt/lists/*

# Set GDAL env vars
ENV GDAL_CONFIG=/usr/bin/gdal-config

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY 15min_city_score.py .

# /data/input  — mount your GeoJSON boundary file here
# /data/output — results are written here
RUN mkdir -p /data/input /data/output

CMD ["python", "-u", "15min_city_score.py"]
