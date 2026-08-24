# BiomodStudio

BiomodStudio is a portable Windows desktop front end for multi-species
`biomod2` workflows. The packaged application is designed to include its own
Python executable, R runtime and R package library, so the destination computer
does not need Python, R or Java installed.

## Supported occurrence tables

- **Single species**: longitude, latitude and an optional 0/1 response column.
- **Long table**: longitude, latitude, species name and an optional 0/1 response.
- **Wide survey table**: longitude, latitude and one 0/1 column per species.

For presence-only data, leave the response column empty. For systematic field
surveys, select presence/absence and provide zeroes for surveyed non-detections.

## Extreme small-sample exploratory mode

The GUI includes an opt-in mode for species with only 2-4 independent presence
raster cells. With exactly two cells, it does not fit a biomod2 model. Instead,
it calculates a 0-1 environmental-similarity surface from standardized distance
to the nearer reference cell and writes a dedicated TIF, PNG, reference table
and warning file. This is an exploratory environmental analogy map, not an SDM.

With 3-4 cells, the mode restricts modeling to MAXNET and SRE, uses at most two
environmental variables, projects full-data models only, and writes an
exploratory mean raster plus a warning file. AUC/TSS values from 3-4 cells must
not be used as evidence of model accuracy.

The mode is disabled by default. A single independent presence cell cannot
produce either output.

## Development run

```powershell
python .\app\main.py
```

Set `BIOMOD_STUDIO_RSCRIPT` when R is not installed in the default location.
The backend requires biomod2 4.3 or newer.

## Portable build

Run `build\build_portable.ps1`. The script creates a one-folder application
containing the GUI, backend scripts and a private R runtime. See comments in the
build script before the first build.
