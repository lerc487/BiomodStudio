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

