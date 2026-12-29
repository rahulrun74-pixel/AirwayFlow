FROM bioconductor/bioconductor_docker:RELEASE_3_21
RUN Rscript -e 'BiocManager::install(c("DESeq2","airway"),ask=FALSE,update=FALSE,ncpus=2); library(DESeq2); library(airway)'
RUN python3 --version
ENV OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
