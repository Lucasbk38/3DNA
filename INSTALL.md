# <img src="https://www.docker.com/wp-content/uploads/2022/03/Moby-logo.png" alt="Docker Logo" height="75"/>

First Install [Docker](https://docs.docker.com/get-docker/)

**Build the image (all platforms, including ARM64 / Apple silicon)**

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`docker build -t 3dna .`

**On macOS and Linux**

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`docker run --rm -v $PWD:$PWD -w $PWD 3dna python -m dna data/plasmid_8k.fasta`

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Genetic algorithm: `docker run --rm -v $PWD:$PWD -w $PWD 3dna python -m gen` (the mount keeps the saved table and `fig.png`; a bare `docker run --rm 3dna` loses them with the container)

**On Windows**

   1. open a PowerShell and run:

   &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`wsl --update`

   2. Restart your computer

   3. Run Docker Desktop

   4. In a PowerShell:

   &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`docker run --rm -v <absolute_path_with_/_instead_of_\>:/3dna 3dna bash -c 'cd /3dna ; python -m dna data/plasmid_8k.fasta'`

<br/>
<br/>

# <img src="https://upload.wikimedia.org/wikipedia/commons/e/ea/Conda_logo.svg" alt="Conda Logo" height="50"/>

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Install first [Miniconda](https://docs.conda.io/en/latest/miniconda.html).

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`conda env create -f environment.yaml`

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Then,

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`conda run -n 3dna python -m dna data/plasmid_8k.fasta`

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;or

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`conda activate 3dna`

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;`python -m dna data/plasmid_8k.fasta`

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Genetic algorithm: `python -m gen`
