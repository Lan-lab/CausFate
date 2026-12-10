# Software environments

The public release was built and tested on x86-64 Ubuntu 22.04.1 with R 4.4.3, Bioconductor 3.20, GCC/GFortran 11.4.0 and the system BLAS/LAPACK. Network learning and single-feature perturbation run entirely in R. The complete source package includes HMMA and HMR. R resolves Seurat namespace references in the original HMR object when it installs the data.

| Task | Environment |
|---|---|
| Install CausFate, fit a graph, score single-feature perturbations, or run the tutorials | [Core R lockfile](renv.lock) |
| Run the R notebooks, simulations or W1/W2 sensitivities | [Notebook R lockfile](notebook-renv.lock) and [Jupyter Python 3.10 freeze](notebook-python-3.10.txt) |
| Run GRN propagation, including CellOracle fits and checkpoint replay | Notebook R environment and [CellOracle Python 3.10 freeze](celloracle-python-3.10.txt) |
| Fit the Python gradient comparators | [CPU comparator Python 3.10 freeze](comparator-python-3.10.txt) and [benchmark instructions](../../benchmark/README.md) |

## Install the pinned R environment

Run from the repository root using R 4.4.3 and a working R source-package toolchain. The release locks were generated with renv 1.3.1. Linux builds need C/C++, Fortran and the development libraries required by the selected R packages. The notebook kernel also needs the ZeroMQ development library. The lockfiles record each package's system requirements where its DESCRIPTION provides them.

Choose the core lockfile below, or set `CAUSFATE_R_LOCK=reproduction/environment/notebook-renv.lock` for the notebook and optional scoring dependencies. The commands install into a dedicated library. Keep `R_LIBS_USER` exported when starting a new R session or Jupyter kernel.

```sh
export R_LIBS_USER="$PWD/.causfate-r-library"
mkdir -p "$R_LIBS_USER"
export CAUSFATE_R_LOCK="${CAUSFATE_R_LOCK:-reproduction/environment/renv.lock}"
Rscript --vanilla -e 'install.packages("renv", lib=Sys.getenv("R_LIBS_USER"), repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'options(BioC_mirror="https://bioconductor.posit.co"); renv::restore(project=getwd(), lockfile=Sys.getenv("CAUSFATE_R_LOCK"), library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
R CMD INSTALL --install-tests --library="$R_LIBS_USER" .
Rscript --vanilla reproduction/environment/validate.R --with-hmr
```

The install command also accepts the `causfate_1.1.0.tar.gz` source asset from the release. The validation script checks both datasets, bulk graph learning and signed single-feature effects. For the simulations alone, the generation guide gives a smaller five-package setup. [Simulation setup](../simulations/README.md)

## Run R notebooks

Use Python 3.10.12 for the recorded Jupyter environment. With the notebook R library and `R_LIBS_USER` from the preceding section, install and register IRkernel in the notebook environment. The notebooks use the kernel name `ir`.

```sh
python3.10 -m venv .causfate-jupyter
. .causfate-jupyter/bin/activate
python -m pip install -r reproduction/environment/notebook-python-3.10.txt
Rscript --vanilla -e 'IRkernel::installspec(name="ir", displayname="R (CausFate)", prefix=Sys.getenv("VIRTUAL_ENV"))'
jupyter kernelspec list
```

## Optional perturbation backends

W1 and W2 call `transport::wasserstein1d()` with orders 1 and 2. The notebook lockfile includes transport 0.15-4. The default `diff_mean`, energy and MMD metrics use R. Seurat brings in the R bridge reticulate. Selecting a Python interpreter is necessary only for GRN propagation.

The GRN runtime used Python 3.10.12, CellOracle 0.18.0, NumPy 1.26.4, SciPy 1.12.0, pandas 1.5.3, anndata 0.10.8 and scikit-learn 1.5.1. Build this environment separately because the Jupyter runner uses different numerical-library versions. The compiled velocyto extension requires Cython and NumPy during its build.

```sh
python3.10 -m venv .causfate-celloracle
export RETICULATE_PYTHON="$PWD/.causfate-celloracle/bin/python"
"$RETICULATE_PYTHON" -m pip install setuptools==70.3.0 wheel==0.48.0 Cython==0.29.37 numpy==1.26.4 pysam==0.24.1
"$RETICULATE_PYTHON" -m pip install --no-build-isolation --no-deps velocyto==0.17.17
"$RETICULATE_PYTHON" -m pip install -r reproduction/environment/celloracle-python-3.10.txt
"$RETICULATE_PYTHON" -m pip check
export PYTHONHASHSEED=0 CAUSFATE_TEST_CELLORACLE=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$RETICULATE_PYTHON" tests/grn_scaled_ko.py
Rscript --vanilla tests/grn-model-replay.R
```

The Python gradient comparators have their own CPU-only environment. The recorded clean install used the PyTorch CPU wheel index and matched all 33 package versions. The original six-case Sparse_3 comparison matched the stored graphs, weights and metrics. For FGES, use the JDK, Tetrad and R packages listed in the benchmark guide. [Comparator instructions](../../benchmark/README.md)

```sh
python3.10 -m venv .causfate-comparators
.causfate-comparators/bin/python -m pip install --extra-index-url https://download.pytorch.org/whl/cpu -r reproduction/environment/comparator-python-3.10.txt
.causfate-comparators/bin/python -m pip check
```

## Version provenance and checks

- The historical project README listed R 4.3.3, Matrix 1.6-5, Seurat 5.0.3, bnlearn 4.9.4 and Rgraphviz 2.46.0. A later recorded S10 audit used R 4.4.3, Matrix 1.7-6, Seurat 5.6.0, bnlearn 4.9.4 and Rgraphviz 2.50.0. Its complete session report identifies the platform and loaded packages. [Recorded S10 session](recorded-S10-session.txt)
- The 1.1.0 core lockfile records the 151 non-base packages in the mandatory dependency closure of the tested Linux installation, plus BiocManager and BiocVersion. The installation used those existing, versioned packages with the operating system's base/recommended library. All other site and user libraries were excluded. It loaded both bundled datasets and ran the R-only tests with transport absent and Python uninitialized. MASS is present through other R packages. The source uses no functions from MASS, statmod or infotheo directly.
- The notebook lockfile adds the IRkernel, rendering and optional analysis packages (including fgsea 1.32.4 for the Fig. S11 refit) from the Linux notebook library. The R locks were generated with `renv::snapshot()`. The release check resolved all 171 package versions in the notebook lock to source archive URLs and verified that each returned HTTP 200. The URL list includes the core packages. A fresh build of all third-party dependencies from those URLs was outside the package installation test. [Versioned R source archives](r-source-archives.tsv)
- The two Python runtime freezes were captured with `pip freeze --all` from the executed Linux environments. The CellOracle environment passed `pip check` and was exercised with the R integration fixtures. The freezes describe installed versions for replay. Fresh dependency resolution was tested separately for the CPU comparators.

The released source archive is 68,905,497 bytes with SHA-256 `e7bdb8f0998743253f7215c7334c92501c5365a1037d1c3b3ac9c6302bdd1202`. On Linux, `R CMD check --no-manual` ran all 11 R test scripts with CellOracle enabled and completed with zero errors. Its compression warning recommends re-encoding the two data files, and its size note reports a 52.3 MB installation. The release preserves the original data file checksums. The separate Python propagation test and a fresh IRkernel load of CausFate 1.1.0 also passed.
