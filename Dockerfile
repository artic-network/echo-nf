FROM rocker/r-ver:4.4.2

# procps provides `ps`, which Nextflow uses to collect task metrics
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

# ECHO (ascertainment branch) installed from GitHub; remotes pulls its R dependencies (future.apply)
RUN R -q -e 'install.packages(c("remotes", "ape", "lubridate"), repos = "https://cloud.r-project.org")' \
    && R -q -e 'remotes::install_github("MAGPIE-SFU/echo@ascertainment", upgrade = "never")' \
    && R -q -e 'library(echo); stopifnot(exists("estimate_ascertainment"))' \
    && R -q -e 'remotes::install_github("beast-dev/RBeast", upgrade = "never")'

CMD ["/bin/bash"]
