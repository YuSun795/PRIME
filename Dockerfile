FROM rocker/r-ver:4.5.1

ENV DEBIAN_FRONTEND=noninteractive
ENV VIRTUAL_ENV=/opt/venv
ENV PATH="/opt/venv/bin:$PATH"

# Install Python and system dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    python3-pip \
    python3-venv \
    build-essential \
    gfortran \
    libcurl4-openssl-dev \
    libxml2-dev \
    libssl-dev \
    libblas-dev \
    liblapack-dev \
    libgit2-dev \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libpcre2-dev \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Create Python virtual environment
RUN python3 -m venv /opt/venv

# Upgrade pip inside venv
RUN pip install --upgrade pip setuptools wheel

# Install R packages
RUN Rscript -e "options(Ncpus=parallel::detectCores()); \
                install.packages(c('data.table','BiocManager'), repos='https://cloud.r-project.org'); \
                BiocManager::install(c('limma','MSstats'), update=FALSE, ask=FALSE)"

# Verify R installation
RUN Rscript -e "library(limma); library(MSstats); packageVersion('MSstats')"

WORKDIR /code

# Install Python dependencies inside venv
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

EXPOSE 5065

CMD ["python", "app.py"]