FROM ubuntu:resolute as drugstone_base
ENV PYTHONDONTWRITEBYTECODE 1
ENV PYTHONUNBUFFERED 1
ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8
ENV TZ=Europe/Berlin
RUN ln -snf /usr/share/zoneinfo/$TZ /etc/localtime && echo $TZ > /etc/timezone

RUN apt-get update && apt-get dist-upgrade -y && apt-get install -y supervisor libgtk-3-dev wget apt-utils
RUN apt-get update && apt-get install -y apt-transport-https ca-certificates curl gnupg lsb-release software-properties-common cron unzip
RUN apt-get autoclean -y && apt-get autoremove -y && apt-get clean -y

RUN #curl -fsSL https://download.docker.com/linux/ubuntu/gpg | apt-key add -

RUN #add-apt-repository "deb [arch=amd64] https://download.docker.com/linux/ubuntu lunar stable"

RUN #apt-get update && apt-get install -y docker-ce docker-ce-cli containerd.io

# Force conda to pick baseline x86-64 builds. Without this the solver uses the CPU of the
# build machine and may select AVX2-only (x86-64-v3) builds such as graph-tool-base *_300,
# which crash with "Illegal instruction" on older production CPUs.
ENV CONDA_OVERRIDE_ARCHSPEC=x86_64
ENV CONDA_DIR /opt/conda
RUN wget "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
RUN bash Miniforge3-$(uname)-$(uname -m).sh -b -p "${CONDA_DIR}"
ENV PATH=$CONDA_DIR/bin:$PATH
RUN chmod +x "${CONDA_DIR}/etc/profile.d/conda.sh"
RUN "${CONDA_DIR}/etc/profile.d/conda.sh"
RUN chmod +x "${CONDA_DIR}/etc/profile.d/mamba.sh"
RUN "${CONDA_DIR}/etc/profile.d/mamba.sh"

RUN conda init bash

RUN mamba update -n base -c defaults mamba conda
RUN mamba install -c conda-forge -y python=3.11 mamba git
# the following update to latest leads to a breaking change in graph-tool for every graph_tool.topology dependency (as of 29-11-2026 in 4.0 and 4.1 graph_tool.topology was replaced by graph_tool.structure)
# source: https://graph-tool.skewed.de/static/docs/4.0/structure.html and https://git.skewed.de/count0/graph-tool/-/tags/release-4.0
RUN mamba update -y --all
RUN mamba install -c conda-forge -y graph-tool=2.55
RUN pip install pip==23
RUN pip install --upgrade pip requests cryptography pyopenssl
RUN chmod 777 -R /opt/conda

FROM drugstone_base

WORKDIR /usr/src/drugstone/

ENV PYTHONDONTWRITEBYTECODE 1
ENV PYTHONUNBUFFERED 1
ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8

RUN apt update && apt upgrade -y
RUN apt install -y supervisor nginx libgtk-3-dev

# ROBUST-BIAS-AWARE uses the same environment as the nfcore/diseasemodulediscovery pipeline, which is available via bioconda
COPY tasks/environments/robust_bias_aware/environment.yml /tmp/robust_bias_aware_environment.yml
#RUN mamba env create --file /tmp/robust_bias_environment.yml
RUN mamba env create -y --file /tmp/robust_bias_aware_environment.yml && mamba clean -afy
# possible permission fix for conda environment
#RUN chmod 777 -R /opt/conda/envs/robust-bias-aware

RUN pip install gunicorn uv

WORKDIR /usr/src/drugstone/
COPY pyproject.toml uv.lock ./
RUN uv export --format requirements.txt -q --no-hashes --output-file requirements.txt
RUN pip install --no-cache-dir -r requirements.txt
RUN rm pyproject.toml
RUN rm uv.lock

COPY ./supervisord.conf /etc/supervisor/conf.d/supervisord.conf
RUN pip install git+https://github.com/repotrial/python_nedrex.git@v2d_update

COPY . /usr/src/drugstone/
