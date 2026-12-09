FROM ubuntu:22.04

MAINTAINER Joshua Orvis <jorvis@gmail.com>
LABEL Description="This image is used to run any bioinformatics utilities/scripts in the Biocode collection"

# https://serverfault.com/a/949998
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get -y update && apt-get install tzdata
RUN ln -fs /usr/share/zoneinfo/America/New_York /etc/localtime
RUN dpkg-reconfigure --frontend noninteractive tzdata

# Ubuntu 22.04's own R (4.1.2) is too old for current CRAN packages such as ggplot2,
# so R comes from CRAN's Ubuntu repository instead:
#  https://cloud.r-project.org/bin/linux/ubuntu/
RUN apt-get install -y --no-install-recommends software-properties-common dirmngr gnupg wget ca-certificates \
 && wget -qO- https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc > /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc \
 && add-apt-repository -y "deb https://cloud.r-project.org/bin/linux/ubuntu $(lsb_release -cs)-cran40/"

# From the best practices guide:
#  https://docs.docker.com/engine/userguide/eng-image/dockerfile_best-practices/#run
# libblas-dev liblapack-dev are for R modules; libcurl4-openssl-dev libssl-dev are for RCurl (needed by phyloseq)
RUN apt-get -y update && apt-get install -y libmldbm-perl python3 python3-pip r-base r-base-dev zlib1g-dev \
    libblas-dev liblapack-dev libxml2-dev libcurl4-openssl-dev libssl-dev \
 && rm -rf /var/lib/apt/lists/*

RUN cpan JORVIS/TIGR/TIGR-0.03.tar.gz

# Each R step ends by checking that its packages load, so a failed install stops the build
RUN Rscript -e "pkgs <- c('tidyr', 'ggplot2', 'ade4', 'ape', 'igraph', 'vegan', 'readr'); \
    install.packages(pkgs, repos='https://cloud.r-project.org/', Ncpus=parallel::detectCores()); \
    for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) stop('Failed to install R package: ', p)"

RUN Rscript -e "install.packages('BiocManager', repos='https://cloud.r-project.org/'); \
    BiocManager::install('phyloseq', ask=FALSE, update=FALSE, Ncpus=parallel::detectCores()); \
    if (!requireNamespace('phyloseq', quietly=TRUE)) stop('Failed to install R package: phyloseq')"

RUN wget -O /usr/bin/report_top20_metaphlan_table.R https://raw.githubusercontent.com/jorvis/biocode/master/general/report_top20_metaphlan_table.R
RUN chmod +x /usr/bin/report_top20_metaphlan_table.R

RUN wget -O /usr/bin/visualize_go_slim_mapping.R https://raw.githubusercontent.com/jorvis/biocode/master/general/visualize_go_slim_mapping.R
RUN chmod +x /usr/bin/visualize_go_slim_mapping.R

RUN pip3 install jinja2
RUN pip3 install biocode==0.13.0
RUN pip3 install numpy
