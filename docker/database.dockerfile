FROM public.ecr.aws/amazonlinux/amazonlinux:2023

RUN dnf -y update \
    && dnf -y install \
    dnf-plugins-core \
    nodejs24 \
    && dnf clean all

# RDS CA bundle so node-postgres can verify the database certificate (TLS is enabled by PGSSLMODE)
RUN mkdir -p /opt/certs && \
    curl -fsSL --retry 3 \
      https://truststore.pki.rds.amazonaws.com/us-east-1/us-east-1-bundle.pem \
      -o /opt/certs/rds.pem && \
    test -s /opt/certs/rds.pem && chmod 0644 /opt/certs/rds.pem
ENV NODE_EXTRA_CA_CERTS=/opt/certs/rds.pem

WORKDIR /deploy/database

COPY database/package*.json ./
RUN npm install --omit=dev

COPY database .

# Remove Python 3.9 and its dependents (including dnf/yum) after all package installs.
RUN dnf -y --setopt=protected_packages= --setopt=clean_requirements_on_remove=False remove python3

CMD ["node", "startDatabaseImport.js", "--schema", "schema.js", "--sources", "sources.js", "--provider", "s3"]
