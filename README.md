# StructMAn

**Structural Mutation Annotation**

StructMAn is a computational pipeline and tool kit to annotate protein sequences to the protein structure level combined with an automatical comprehensive structural analysis. The method was initially designed to focus on specifically given individual positions in protein sequences, but evolved over time to process full protein sequences.  \
Apart from the short overview, you can find a more detailed explanation of the tool on 
[ReadTheDocs](https://structman.readthedocs.io/en/main/). 

## Installation

Requirements: Linux (x86_64 or aarch64), bash, curl or wget, tar and gzip. The installer uses conda if it finds it,
otherwise it offers to install [Miniforge](https://github.com/conda-forge/miniforge). It sets up a conda environment with
StructMAn and its tools (MMseqs2, foldseek with LoLalign, smssp, optionally MODELLER), writes the config, creates the
database (a local SQLite file, or one on a MySQL server) and downloads the search data from the StructMAn data release
on Zenodo. Structures are downloaded at runtime, so no local PDB or AlphaFold DB is needed.

* Download StructMAn and run the installer inside the downloaded folder:
  ```
  git clone https://github.com/kalininalab/StructMAn.git
  cd StructMAn
  ./install.sh [optional flags listed below]
  ```
  * `-e NAME|PATH` conda environment name, or a path for a prefix environment. Default: `structman`
  * `-s DIR` Storage folder for the search DBs, the structure cache, temporary files and the local database. Default: `<environment>/share/structman`
  * `-f DIR` Folder of the local SQLite database. Default: the storage folder
  * `-m KEY` MODELLER licence key. **Only required when StructMAn is used for automated modelling.** Without it MODELLER is not installed. (Granted for academic use only by [salilab](https://salilab.org/modeller/))
  * `-c HOST`, `-d USER`, `-p PASSWORD` A MySQL server, its account and password, instead of the local SQLite database
  * `-F` Also download the foldseek DB of the PDB, for the hit expansion (~1.7 GB, 2.5 GB on disk)
  * `-A` Also download the AlphaFold DB search database, for homologous AlphaFold models (~250 MB)
  * `-I` Also build the MMseqs2 indexes: faster searches, 1.75 GB more disk for the PDB
  * `-N` No data download; the search data is then installed at the first run
  * `-u URL|DIR` Data release to download from. Default: the Zenodo record of the package
  * `-t FILE` Config template. Default: the one next to the installer
  * `-b DIR` Where to install Miniforge if no conda is found. Default: `~/miniforge3`
  * `-y` Do not ask before installing Miniforge
  * `-v` Show the output of every step. **When having issues with the installation**, please provide this output.
  * `-h` Show all options

 The installation script generates a StructMAn config file that is used automatically. This file can be copied and
 modified for further usage (for example to use specific database instances).

 * Switch into the corresponding environment
   ```
   conda activate 'environment name'
   ```
 * Run StructMAn
   ```
   structman -i my_example.fasta
   ```

## Release legacy-oct12-v1 (joined release with StructGuy and StructGuy_evaluation)
StructMAn 3.0.0 (tags `3.0.0` and `legacy-oct12-v1`) is the StructMAn part of the joined release `legacy-oct12-v1`,
which reproduces the [StructGuy](https://github.com/kalininalab/structguy) model with the code state of 12 October 2026.
The same tag marks the matching state in the three repositories:

| Repository | Tag | Content |
|---|---|---|
| [StructMAn](https://github.com/kalininalab/StructMAn) | `legacy-oct12-v1` | StructMAn 3.0.0 (this repository) |
| [structguy](https://github.com/kalininalab/structguy) | `legacy-oct12-v1` | StructGuy 1.1.0, Oct 12 code state with compatibility fixes and structural-alignment MSA features |
| [StructGuy_evaluation](https://github.com/kalininalab/StructGuy_evaluation) | `legacy-oct12-v1` | Configurations, scripts and results of the legacy benchmarks |

To install this state, check out the tag before running the installer:
```
git clone https://github.com/kalininalab/StructMAn.git
cd StructMAn
git checkout legacy-oct12-v1
./install.sh
```
Then install StructGuy at its `legacy-oct12-v1` tag into the same environment, following the
[StructGuy README](https://github.com/kalininalab/structguy/tree/legacy-oct12-v1). See [changelog.txt](changelog.txt) for
the changes of this version and the known issues of this release.
