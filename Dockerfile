# Freezes the R/Bioconductor environment recorded in renv.lock (R 4.6.0,
# Bioconductor 3.23, IPO2 from gitlab.com/CarlBrunius/IPO2, legacy IPO).
#
# Build:
#   docker build --build-arg GIT_COMMIT=$(git describe --always --dirty) -t xcms-pipeline .
# Run (see README.md):
#   docker run --rm -v /path/to/data:/data xcms-pipeline Rscript scripts/run_peak_picking.R /data
# Tests:
#   docker run --rm xcms-pipeline Rscript tests/testthat.R

# Pinned by digest: a moving tag would change R and system libraries under
# renv.lock on every rebuild.
FROM bioconductor/bioconductor_docker:3.23-R-4.6.0@sha256:b10002b39efa30c3779ad839549806ebdbb29b3266f0d2428478b04426e55929

# netCDF headers for mzR
RUN apt-get update && apt-get install -y --no-install-recommends \
    libnetcdf-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# renv files before the code, so package installs stay cached when only
# R/ or scripts/ change.
COPY .Rprofile renv.lock ./
COPY renv/activate.R renv/settings.json ./renv/
COPY docker/install_packages.R ./docker/install_packages.R

# The container is already isolated, so renv's sandbox isn't needed.
ENV RENV_CONFIG_SANDBOX_ENABLED=FALSE
# The base image preloads BiocManager before renv activates; silence renv's
# resulting namespace warning.
ENV RENV_CONFIG_NAMESPACES_CHECK=FALSE
RUN Rscript -e "install.packages('renv', repos = 'https://cloud.r-project.org')"
RUN Rscript docker/install_packages.R

COPY R/ ./R/
COPY scripts/ ./scripts/
COPY tests/ ./tests/

# Commit recorded in each run's run_info file (.git isn't copied into the
# image). Last, so changing it doesn't invalidate the package layers.
ARG GIT_COMMIT=unknown
ENV XCMS_PIPELINE_COMMIT=$GIT_COMMIT
