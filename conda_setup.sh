#!/bin/bash
# create the compPASS environment (platform independent)
${CONDA_EXE:-conda} env create -f environment.yml
