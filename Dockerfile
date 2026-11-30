ARG BASE_IMAGE=openmodelica/openmodelica:v1.27.1-minimal
FROM ${BASE_IMAGE}
USER root
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-numpy python3-scipy python3-sympy && rm -rf /var/lib/apt/lists/*
RUN useradd --create-home --user-group --uid 10001 --shell /bin/bash prolab
COPY runtime/install.mos runtime/run.sh /opt/prolab/
ENV HOME=/home/prolab
ENV OPENMODELICALIBRARY=/home/prolab/.openmodelica/libraries
USER prolab
WORKDIR /home/prolab
RUN omc --version && omc --version | grep -E '(^|[^0-9])1\.27\.1([^0-9]|$)' && omc /opt/prolab/install.mos
ENTRYPOINT ["/bin/bash", "/opt/prolab/run.sh"]
