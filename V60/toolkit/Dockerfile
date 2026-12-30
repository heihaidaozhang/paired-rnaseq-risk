# Reference recipe, untested. Build from the toolkit directory.
FROM bioconductor/bioconductor_docker:RELEASE_3_21
USER root
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-venv && rm -rf /var/lib/apt/lists/*
RUN Rscript --vanilla -e 'BiocManager::install(c("limma","edgeR"), ask=FALSE, update=FALSE)'
RUN python3 -m venv /opt/pg
ENV PATH="/opt/pg/bin:${PATH}" PYTHONDONTWRITEBYTECODE=1
WORKDIR /opt/pairguide
COPY requirements.txt .
RUN python -m pip install --no-cache-dir -r requirements.txt
COPY pairguide ./pairguide
COPY example ./example
COPY tests ./tests
COPY LICENSE README.md ./
RUN python -m unittest discover -s tests -v
ENTRYPOINT ["python","-m","pairguide"]

