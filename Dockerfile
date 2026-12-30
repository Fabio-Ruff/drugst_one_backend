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
RUN mamba update -y --all
RUN mamba install -c conda-forge graph-tool=3.9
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

# ROBUST-BIAS-AWARE uses the same environment as the nfcore/diseasemodulediscovery pipeline (and is loaded via bioconda)
COPY tasks/environments/robust_bias_aware/environment.yml /tmp/robust_bias_aware_environment.yml
RUN mamba env create -y --file /tmp/robust_bias_aware_environment.yml && mamba clean -afy
# ROBUST uses the same environment as the nfcore/diseasemodulediscovery pipeline (and is loaded via bioconda)
COPY tasks/environments/robust/environment.yml /tmp/robust_environment.yml
RUN mamba env create -y --file /tmp/robust_environment.yml && mamba clean -afy
# DIAMOND uses the same environment as the nfcore/diseasemodulediscovery pipeline (and is loaded via bioconda)
COPY tasks/environments/diamond/environment.yml /tmp/diamond_environment.yml
RUN mamba env create -y --file /tmp/diamond_environment.yml && mamba clean -afy

RUN pip install gunicorn poetry poetry-plugin-export

WORKDIR /usr/src/drugstone/
COPY pyproject.toml poetry.lock ./
RUN poetry export -f requirements.txt --output requirements.txt --without-hashes
RUN pip install --no-cache-dir -r requirements.txt
RUN rm pyproject.toml
RUN rm poetry.lock

COPY ./supervisord.conf /etc/supervisor/conf.d/supervisord.conf
RUN pip install git+https://github.com/repotrial/python_nedrex.git@v2d_update

COPY . /usr/src/drugstone/
