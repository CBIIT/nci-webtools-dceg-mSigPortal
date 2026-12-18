FROM nvidia/cuda:12.9.2-runtime-amzn2023

RUN dnf -y --releasever=latest update \
    && dnf -y install \
    gcc \
    git \
    nodejs24 \
    python3.13 \
    python3.13-devel \
    python3.13-pip \
    && dnf clean all


# RDS CA bundle so node-postgres can verify the database certificate (TLS is enabled by PGSSLMODE)
RUN mkdir -p /opt/certs && \
    curl -fsSL --retry 3 \
      https://truststore.pki.rds.amazonaws.com/us-east-1/us-east-1-bundle.pem \
      -o /opt/certs/rds.pem && \
    test -s /opt/certs/rds.pem && chmod 0644 /opt/certs/rds.pem
ENV NODE_EXTRA_CA_CERTS=/opt/certs/rds.pem

RUN mkdir -p /deploy/app /deploy/logs
WORKDIR /deploy/app


# install pytorch (cu129 wheels to match the base image)
ENV PYTHON_BIN=python3.13
RUN python3.13 -m pip install --no-cache-dir "torch>=2.5,<3" --index-url https://download.pytorch.org/whl/cu129
ENV LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/usr/local/lib/python3.13/site-packages/nvidia/cudnn/lib/:/usr/local/lib/python3.13/site-packages/nvidia/cuda_cupti/lib/

# install SigProfilerExtractor (editable: a regular install would pick up the fork's stale committed build/lib)
RUN python3.13 -m pip install --no-cache-dir -e 'git+https://github.com/xtmgah/SigProfilerExtractor@python313#egg=SigProfilerExtractor' \
    "SigProfilerAssignment>=1.1.5,<1.2" "sigProfilerPlotting>=1.4.3,<1.5" "SigProfilerMatrixGenerator>=1.4,<1.5" \
    "pypdf>=6,<7" "reportlab>=4,<6" "numpy>=2.1,<3" "pandas>=2.2.3,<3" "matplotlib>=3.9,<4"

# install genomes
## NOTE: genomes do not need to be installed. They are saved on the host in [app]/data and mounted as a volume to the 
## sigprofilermatrixgenerator install directory. Verify path with "pip3 list"
# RUN python3 -c "from SigProfilerMatrixGenerator import install as genInstall; \
#     genInstall.install('GRCh37', rsync=False, bash=True)"
# genInstall.install('GRCh38', rsync=False, bash=True); \
# genInstall.install('mm10', rsync=False, bash=True)"

COPY extraction-service/package*.json /deploy/app/

RUN npm install \
    && rm -rf /usr/lib/nodejs24/lib/node_modules/npm /usr/bin/npm* /usr/bin/npx*

# copy the rest of the application
COPY extraction-service /deploy/app/

# Create ENV file so nodejs doesn't crash https://github.com/nodejs/node/issues/50993
RUN touch .env

# ensure symlink exists for /data/genomes
ENV GENOME_PATH=/usr/local/lib/python3.13/site-packages/SigProfilerMatrixGenerator/references/chromosomes/tsb
RUN mkdir -p /data/genomes ${GENOME_PATH} \
    && rm -rf ${GENOME_PATH} \
    && ln -sf /data/genomes ${GENOME_PATH}

# PyTorch requires setuptools; update it and its vendored dependencies for Prisma.
# Remove the flagged Python 3.9 interpreter and pip without dependency autoremove.
# This also removes dnf/yum; keep it after all package installs.
RUN python3.13 -m pip install --no-cache-dir --upgrade "setuptools>=84.1.0,<85" \
    && dnf -y --setopt=protected_packages= --setopt=clean_requirements_on_remove=False remove \
    python3 \
    python3.13-pip

CMD ["node", "--env-file=.env", "worker.js"]
