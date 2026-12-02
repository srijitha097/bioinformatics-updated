# Run summary

The host reported macOS ARM64, Apple M5, 10 CPU cores, 16 GB memory and 118 GiB available disk space at intake. The sandbox restricted process listing and the initial sysctl query. Hardware inventory came from System Profiler. Analysis commands used single-threaded BLAS and OpenMP settings. Existing project environments were inspected and used without reinstalling packages into them.

The executed Python runtime was Conda Python 3.11.18 with NumPy 2.4.6, pandas 2.3.3, SciPy 1.17.1 and Matplotlib 3.11.2. statsmodels 0.15.0 was present. matchms and RDKit were absent from that runtime. A separate repository-local environment installed matchms 0.33.1 and RDKit 2026.9.3 for independent score and structure checks. The initial R runtime was R 4.5.3 with limma 3.66.0. It lacked XCMS, Spectra, MSnbase, mzR, faahKO and BiocManager. Conda 26.7.1 reported the osx-arm64 platform.

The primary faahKO URLs returned HTTP 404. A versioned Posit Bioconductor mirror supplied the verified archive. The human mzML smoke transfer timed out after 160 seconds at 2,159,781 of 228,145,110 bytes. The partial file is retained under an ignored .part name. The deposited human abundance workflow succeeded independently of the transfer. The first ARM64 XCMS environment attempt failed because the available XCMS required R 4.4 dependencies. A repository-local retry installed R 4.4.3, XCMS 4.4.0, Spectra 1.16.0 and limma 3.62.1. The smoke and full faahKO runs succeeded despite an mzR warning about differing Rcpp build and runtime versions.

Successful analyses are written to each project's `results/` and `figures/` directories. The final validation checklist records the tested scope. No GitHub publication was performed.
