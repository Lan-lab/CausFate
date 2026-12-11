# Software environments

The notebooks use x86-64 Ubuntu 22.04.1 with R 4.4.3, Bioconductor 3.20, GCC/GFortran 11.4.0 and the system BLAS/LAPACK. Network learning and single-feature perturbation run entirely in R. The complete source package includes HMMA and HMR. R resolves Seurat namespace references in the original HMR object when it installs the data.

| Task | Environment |
|---|---|
| Install CausFate, fit a graph, score single-feature perturbations, or run the tutorials | [Core R lockfile](renv.lock) |
| Run the R notebooks, simulations or W1/W2 sensitivities | [Notebook R lockfile](notebook-renv.lock) and [Jupyter Python 3.10 freeze](notebook-python-3.10.txt) |
| Run GRN propagation, including CellOracle fits and checkpoint replay | Notebook R environment and [CellOracle Python 3.10 freeze](celloracle-python-3.10.txt) |
| Fit the Python gradient comparators | [CPU comparator Python 3.10 freeze](comparator-python-3.10.txt) and [benchmark instructions](../../benchmark/README.md) |

## Install the pinned R environment

Run from the repository root using R 4.4.3 and a working R source-package toolchain. The lockfiles use renv 1.3.1. Linux builds need C/C++, Fortran and the development libraries required by the selected R packages. The notebook kernel also needs the ZeroMQ development library. The lockfiles record each package's system requirements where its DESCRIPTION provides them.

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

The validation script checks both datasets, bulk graph learning and signed single-feature effects. The simulation guide describes the atlas input and the four- and nine-method benchmark options. [Simulation setup](../simulations/README.md)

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

## Recorded environments

The core lockfile contains the dependencies for network learning and single-feature KO. The notebook lockfile adds IRkernel, rendering and optional analysis packages. The exact R package sources are listed in the [source archive index](r-source-archives.tsv). The Python version lists record the environments used for Jupyter, CellOracle and the gradient-based comparators.
