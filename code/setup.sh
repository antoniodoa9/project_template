#!/usr/bin/env bash
# Instala todos los paquetes de R y de Python dentro del repositorio (software/), sin sudo
set -e
cd "$(dirname "$0")"
SOFT="$(pwd)/../software"
mkdir -p "$SOFT/deps_R" "$SOFT/tmp"
export TMPDIR="$SOFT/tmp"
export R_LIBS_USER="$SOFT/deps_R"

# Entorno virtual de Python dentro del repositorio (software/venv_py), sin sudo. Lo usa la A8 y, si hace falta, da cmake (abajo).
# El entorno se crea sin pip, porque en Ubuntu crearlo con pip exige el paquete python3-venv (sudo apt), y pip se instala con get-pip.py, el instalador oficial de pip
if [ ! -x "$SOFT/venv_py/bin/pip" ]; then
  python3 -m venv --without-pip "$SOFT/venv_py"
  curl -fsSL https://bootstrap.pypa.io/get-pip.py -o "$SOFT/tmp/get-pip.py"
  "$SOFT/venv_py/bin/python" "$SOFT/tmp/get-pip.py" --no-cache-dir --disable-pip-version-check
fi

# Paquetes de R. Se piden en versión binaria (ya compilada para Ubuntu) a Posit Package Manager, el repositorio de CRAN de
# Posit, y en concreto la copia de CRAN del 28/11/2026, día de la ejecución final, para que las versiones no cambien
# (https://packagemanager.posit.co/client/#/repos/cran/setup). Compilar desde el código fuente pedía librerías de
# desarrollo del sistema (libharfbuzz-dev, libfribidi-dev...), que solo se instalan con sudo. Si el sistema no es Ubuntu
# o Posit no responde, se usa el CRAN de siempre y se compila todo, como antes
export UBUNTU_SETUP="$(. /etc/os-release 2>/dev/null; echo "${UBUNTU_CODENAME:-}")"
# Algunos binarios enlazan con librerías del sistema que pueden faltar (libuv para el paquete fs, glpk para igraph);
# entonces se compilan desde el código fuente con la copia de la librería que trae el propio paquete (abajo).
# fs compila su copia de libuv con cmake: si no hay cmake ni libuv en el sistema, se instala cmake con pip en el entorno de Python
export USE_BUNDLED_LIBUV=1
if ! command -v cmake > /dev/null && ! ldconfig -p 2>/dev/null | grep -q 'libuv\.so\.1'; then
  "$SOFT/venv_py/bin/pip" install --no-cache-dir --disable-pip-version-check 'cmake>=3.25,<5'
  export PATH="$SOFT/venv_py/bin:$PATH"
fi
Rscript -e "
options(timeout = 1200)
lib  <- Sys.getenv('R_LIBS_USER')
cran <- c('BiocManager', 'igraph', 'optparse', 'httr', 'jsonlite')
bioc <- c('STRINGdb', 'clusterProfiler', 'org.Hs.eg.db', 'enrichplot')
cran_fuente <- 'https://cloud.r-project.org'
repo <- cran_fuente
version_ubuntu <- Sys.getenv('UBUNTU_SETUP')
if (nzchar(version_ubuntu)) {
  # Posit elige el binario según la versión de R que figura en la cabecera de la petición (lo indica su documentación)
  options(HTTPUserAgent = sprintf('R/%s R (%s)', getRversion(),
    paste(getRversion(), R.version[['platform']], R.version[['arch']], R.version[['os']])))
  posit <- paste0('https://packagemanager.posit.co/cran/__linux__/', version_ubuntu, '/2026-11-28')
  responde <- tryCatch(nrow(available.packages(repos = posit)) > 0, error = function(e) FALSE)
  if (responde) repo <- posit
}
cat('Repositorio de CRAN:', repo, '\\n')
# Si bioconductor.org no responde (pasó el 29/11 durante horas), se usa la copia de Bioconductor de Posit
# (https://packagemanager.posit.co/client/#/repos/bioconductor/setup). Se le piden los repositorios de la versión 3.24,
# la que corresponde a R 4.6 y la de la ejecución final, porque el config.yaml de esa copia todavía indica la 3.23
options(timeout = 30)
bioc_responde <- tryCatch(length(readLines('https://bioconductor.org/config.yaml', n = 1, warn = FALSE)) > 0,
                          error = function(e) FALSE, warning = function(w) FALSE)
options(timeout = 1200)
bioc_posit <- character(0)
if (!bioc_responde) {
  cat('bioconductor.org no responde: se usa la copia de Bioconductor de Posit\\n')
  base <- 'https://packagemanager.posit.co/bioconductor/packages/3.24'
  bioc_posit <- c(BioCsoft = paste0(base, '/bioc'), BioCann = paste0(base, '/data/annotation'),
                  BioCexp = paste0(base, '/data/experiment'))
}
# BiocManager toma de aquí las dependencias de CRAN de los paquetes de Bioconductor
options(repos = c(CRAN = repo, bioc_posit))
falta <- function(p) p[!p %in% rownames(installed.packages(lib.loc = lib))]
instalar <- function() {
  if (length(falta(cran)) > 0) install.packages(falta(cran), lib = lib, Ncpus = 4)
  if (length(falta(bioc)) > 0) {
    if (bioc_responde) BiocManager::install(falta(bioc), lib = lib, ask = FALSE, update = FALSE, Ncpus = 4)
    else install.packages(falta(bioc), lib = lib, Ncpus = 4)
  }
}
instalar()
# Comprobación: cada paquete instalado tiene que poder cargarse. Si un binario necesita una librería que no está en el
# sistema, falla al cargarse él y todo lo que depende de él; esos se recompilan desde el código fuente y se repite la instalación
carga <- function(p) suppressWarnings(suppressMessages(requireNamespace(p, quietly = TRUE)))
instalados <- rownames(installed.packages(lib.loc = lib))
sin_cargar <- instalados[!sapply(instalados, carga)]
if (length(sin_cargar) > 0) {
  cat('Se compilan desde el código fuente porque el binario no carga:', sin_cargar, '\\n')
  install.packages(sin_cargar, lib = lib, repos = cran_fuente, type = 'source', Ncpus = 4)
  instalar()
}
"
# Comprobación final en una sesión de R nueva: en la anterior siguen cargados los intentos fallidos con los binarios,
# y un paquete ya recompilado podría parecer que no carga
Rscript -e "
lib  <- Sys.getenv('R_LIBS_USER')
paquetes <- c('BiocManager', 'igraph', 'optparse', 'httr', 'jsonlite', 'STRINGdb', 'clusterProfiler', 'org.Hs.eg.db', 'enrichplot')
faltan <- paquetes[!paquetes %in% rownames(installed.packages(lib.loc = lib))]
if (length(faltan) > 0) stop('Faltan paquetes: ', paste(faltan, collapse = ', '))
no_cargan <- paquetes[!sapply(paquetes, function(p) suppressWarnings(suppressMessages(requireNamespace(p, quietly = TRUE))))]
if (length(no_cargan) > 0) stop('No cargan: ', paste(no_cargan, collapse = ', '), '. Faltan librerías del sistema (ver README)')
"
# Paquetes de Python de la A8. Versiones fijas, las probadas; --no-cache-dir para no escribir nada fuera del repositorio. Si ya están, pip no hace nada
"$SOFT/venv_py/bin/pip" install --no-cache-dir --disable-pip-version-check numpy==2.5.5 scipy==1.18.1 scikit-learn==1.9.1 igraph==1.0.0 matplotlib==3.11.2
echo "setup.sh terminado"
