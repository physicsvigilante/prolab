ARG BASE_IMAGE=openmodelica/openmodelica@sha256:ac9a0223e69b8055d444b42f58ccb9680342b56848c68b81385bf83d7c0ba824
FROM ${BASE_IMAGE}
USER root
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-numpy python3-scipy python3-sympy && rm -rf /var/lib/apt/lists/*
RUN useradd --create-home --user-group --uid 10001 --shell /bin/bash prolab
COPY runtime/install.mos runtime/run.sh /opt/prolab/
ENV HOME=/home/prolab
ENV OPENMODELICALIBRARY=/home/prolab/.openmodelica/libraries
# Experiment-only dependencies, pinned to the previously qualified sources.
ADD https://codeload.github.com/dzimmer/PlanarMechanics/tar.gz/8cfd91913caf663ee4b7918790165a266f477f95 /tmp/pm.tar.gz
ADD https://codeload.github.com/physicsvigilante/sollab/tar.gz/7d18b5a40f5d48329316b64b7719903e8ab4ec40 /tmp/sollab.tar.gz
RUN mkdir -p /opt/planarmechanics /opt/sollab && tar --no-same-owner -xzf /tmp/pm.tar.gz --strip-components=1 -C /opt/planarmechanics && tar --no-same-owner -xzf /tmp/sollab.tar.gz --strip-components=1 -C /opt/sollab && rm /tmp/pm.tar.gz /tmp/sollab.tar.gz
USER prolab
WORKDIR /home/prolab
RUN omc --version && omc --version | grep -E '(^|[^0-9])1\.27\.1([^0-9]|$)' && /bin/bash -o pipefail -c 'omc /opt/prolab/install.mos | tee /home/prolab/msl-install.log'
ENTRYPOINT ["/bin/bash", "/opt/prolab/run.sh"]
