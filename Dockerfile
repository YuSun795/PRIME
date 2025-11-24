FROM python:3.12-slim

ENV DEBIAN_FRONTEND=noninteractive

# System deps for R + compiling Bioconductor packages like limma
RUN apt-get update && apt-get install -y --no-install-recommends \
    r-base r-base-dev \
    build-essential gfortran \
    libcurl4-openssl-dev \
    libxml2-dev \
    libssl-dev \
    libblas-dev \
    liblapack-dev \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# (Optional) Install R packages you need
RUN Rscript -e "install.packages('data.table', repos='http://cran.r-project.org')"
RUN Rscript -e "install.packages('BiocManager', repos='https://cloud.r-project.org'); \
                BiocManager::install('limma', update=FALSE, ask=FALSE)"
RUN Rscript -e "library(limma); packageVersion('limma')"

# Set working directory
WORKDIR /code

# Install Python dependencies
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Copy project files
COPY . .

# Expose Dash port
EXPOSE 5065

# Run app
CMD ["python", "app.py"]