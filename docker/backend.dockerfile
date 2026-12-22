FROM public.ecr.aws/amazonlinux/amazonlinux:2023

RUN dnf -y update \
    && dnf -y install spal-release \
    && dnf -y install \
    dnf-plugins-core \
    git \
    tar \
    nodejs24 \
    python3.13 \
    python3.13-pip \
    R-4.3.2 \
    bcftools \
    glpk \
    libuv \
    libcurl-devel \
    && dnf clean all

# RDS CA bundle so node-postgres can verify the database certificate (TLS is enabled by PGSSLMODE)
RUN mkdir -p /opt/certs && \
    curl -fsSL --retry 3 \
      https://truststore.pki.rds.amazonaws.com/us-east-1/us-east-1-bundle.pem \
      -o /opt/certs/rds.pem && \
    test -s /opt/certs/rds.pem && chmod 0644 /opt/certs/rds.pem
ENV NODE_EXTRA_CA_CERTS=/opt/certs/rds.pem

RUN mkdir -p /deploy/server /deploy/logs

# install system fonts
RUN cd /tmp && \
    git clone https://github.com/xtmgah/SigProfilerPlotting && \
    cp /tmp/SigProfilerPlotting/fonts/* /usr/share/fonts && \
    fc-cache -fv;

# install python packages
ENV PYTHON_BIN=python3.13
ARG PY_PINS="numpy>=2.1,<3 pandas>=2.2.3,<3 matplotlib>=3.9 seaborn==0.13.2"
RUN python3.13 -m pip install --no-cache-dir -e 'git+https://github.com/xtmgah/SigProfilerPlotting@python313#egg=SigProfilerPlotting' ${PY_PINS}
RUN python3.13 -m pip install --no-cache-dir -e 'git+https://github.com/xtmgah/SigProfilerMatrixGenerator@python313#egg=SigProfilerMatrixGenerator' ${PY_PINS}
# Simulator and Clusters declare PyPI SPMG/SPP (and Extractor) deps that would replace the forks
RUN python3.13 -m pip install --no-cache-dir --no-deps SigProfilerSimulator==1.2.2 \
    && python3.13 -m pip install --no-cache-dir 'fastrand>=1.2'
RUN python3.13 -m pip install --no-cache-dir --no-deps -e 'git+https://github.com/xtmgah/SigProfilerClusters@python313#egg=SigProfilerClusters' \
    && python3.13 -m pip install --no-cache-dir statsmodels scipy ${PY_PINS}

# install genomes
# NOTE: genomes do not need to be installed. They are saved on the host in [app]/data and mounted as a volume to the 
# sigprofilermatrixgenerator install directory. Verify path with "pip3 list"
# RUN python3 -c "\
# from SigProfilerMatrixGenerator import install as genInstall; \
# genInstall.install('GRCh37', rsync=False, bash=True); \
# genInstall.install('GRCh38', rsync=False, bash=True); \
# genInstall.install('mm10', rsync=False, bash=True)"

WORKDIR /deploy/server

# install R packages
COPY server/.Rprofile .
COPY server/install.R .
COPY server/r-packages .

RUN mkdir -p /root/.R && echo "CXX11STD = -std=gnu++14" >> /root/.R/Makevars
# RedeR (a TreeAndLeaf dependency) bundles a Java desktop app whose jar carries a flagged xmlrpc library.
# The image has no Java runtime and only TreeAndLeaf's R functions are used, so the jar is removed;
# the last command fails the build if TreeAndLeaf stops working without it.
RUN Rscript install.R \
    && rm -rf "$(Rscript -e 'cat(system.file("java", package = "RedeR"))')" \
    && Rscript -e 'library(TreeAndLeaf); stopifnot(inherits(treeAndLeaf(hclust(dist(USArrests))), "igraph"))'

# install npm packages
COPY server/package*.json /deploy/server/

# the bundled npm CLI is removed afterwards (not needed at runtime; it carries flagged dependencies)
RUN npm install \
    && rm -rf /usr/lib/nodejs24/lib/node_modules/npm /usr/bin/npm* /usr/bin/npx*

# copy the rest of the application
COPY server .

# Create ENV file so nodejs doesn't crash https://github.com/nodejs/node/issues/50993
RUN touch .env

# ensure symlink exists for /data/genomes
ENV GENOME_PATH=/src/sigprofilermatrixgenerator/SigProfilerMatrixGenerator/references/chromosomes/tsb
RUN mkdir -p /data/genomes ${GENOME_PATH} \
    && rm -rf ${GENOME_PATH} \
    && ln -sf /data/genomes ${GENOME_PATH}

# Remove the flagged system Python 3.9 and its dependents (including dnf/yum) after all package installs.
# pip is only needed at build time, so the flagged python3.13-pip is removed with it.
# The bcftools rpm requires /usr/bin/python3 only for plot-vcfstats, so it is reinstalled without deps;
# SigProfilerClusters needs the bcftools binary.
RUN dnf download --destdir /tmp/rpms bcftools \
    && dnf -y --setopt=protected_packages= --setopt=clean_requirements_on_remove=False remove \
    python3 \
    python3.13-pip \
    && rpm -i --nodeps /tmp/rpms/bcftools-*.rpm \
    && rm -rf /tmp/rpms \
    && bcftools --version

CMD ["./node_modules/.bin/pm2-runtime", "start", "pm2.config.json", "--only", "prod"]
