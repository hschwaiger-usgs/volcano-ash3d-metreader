#!/bin/bash

#      This file is a component of the volcanic ash transport and dispersion model Ash3d,
#      written at the U.S. Geological Survey by Hans F. Schwaiger (hschwaiger@usgs.gov),
#      Larry G. Mastin (lgmastin@usgs.gov), and Roger P. Denlinger (roger@usgs.gov).

#      The model and its source code are products of the U.S. Federal Government and therefore
#      bear no copyright.  They may be copied, redistributed and freely incorporated 
#      into derivative products.  However as a matter of scientific courtesy we ask that
#      you credit the authors and cite published documentation of this model (below) when
#      publishing or distributing derivative products.

#      Schwaiger, H.F., Denlinger, R.P., and Mastin, L.G., 2012, Ash3d, a finite-
#         volume, conservative numerical model for ash transport and tephra deposition,
#         Journal of Geophysical Research, 117, B04204, doi:10.1029/2011JB008968. 

#      We make no guarantees, expressed or implied, as to the usefulness of the software
#      and its documentation for any purpose.  We assume no responsibility to provide
#      technical support to users of this software.

# Shell script that downloads gfs/hrrr/ecmwf forecast data files for the date supplied
# on the command line.

# Check environment variables WINDROOT and USGSROOT
#  WINDROOT = location where the downloaded windfiles will be placed.
#  USGSROOT = location where the MetReader tools and scripts were placed.
# Please edit these to suit your system or ensure WINDROOT/USGSROOT are set as environment
# variables in ${HOME}/.bash_profile or ${HOME}/.bashrc
if [ -z ${WINDROOT} ];then
 # default location
 WINDROOT="/data/WindFiles"
fi
if [ -z ${USGSROOT} ];then
 # default location
 USGSROOT="/opt/USGS"
fi

if [ $# -eq 0 ]
  then
  echo "No arguments supplied"
  echo "Usage: get_NWP_testfiles_FC.sh YYYY MM DD"
  echo "Note: HRRR data are only archived for 2 days."
  exit 1
else
  YYYY=$1
  MM=$2
  DD=$3
fi

# You can override the date here:
#YYYY=2018
#MM=06
#DD=20

YYYYMMDD=${YYYY}${MM}${DD}
# Where to store the downloads
DATAHOME="${WINDROOT}/NWP_testfiles/Forecasts/GRIB"
mkdir -p ${DATAHOME}/${YYYYMMDD}
cd ${DATAHOME}/${YYYYMMDD}

FC=00    # which forecast package
FCend=6  # number of forecast hours to download (starting at 0)
         # This only replaces one character so this shouldn't be >9

YYYYMMDDHH=${YYYY}${MM}${DD}${FC}

# This site hold the past 10 days or so of forecast packages
NCEPSERVER="https://nomads.ncep.noaa.gov/pub/data/nccf/com"
ECMWFSERVER="https://data.ecmwf.int/forecasts"

GFSROOT_remote="${NCEPSERVER}/gfs/prod/gfs.${YYYYMMDD}/${FC}/atmos/"
GDASROOT_remote="${NCEPSERVER}/gfs/prod/gdas.${YYYYMMDD}/${FC}/atmos/"
HRRRCONROOT_remote="${NCEPSERVER}/hrrr/prod/hrrr.${YYYYMMDD}/conus"
HRRRAKROOT_remote="${NCEPSERVER}/hrrr/prod/hrrr.${YYYYMMDD}/alaska"
ECMWF_remote="${ECMWFSERVER}/${YYYYMMDD}/${FC}z/ifs/0p25/oper"

WGETOPT="--tries=50"
# If you get a certificate error, update your system's trusted root certificates
#  sudo dnf install ca-certificates
#  sudo update-ca-trust
# Or you can disable certificate checking as a wget options (not recommended)
#WGETOPT="--no-check-certificate --tries=50"

# Downloading all forecast files with 1-hour steps
FCincr=1
t=0
while [ "$t" -le "$FCend" ]; do
  wget ${WGETOPT} ${GFSROOT_remote}/gfs.t${FC}z.pgrb2.0p25.f00${t}                # ~520 Mb : GFS  0.25   iwf = 22
  wget ${WGETOPT} ${GFSROOT_remote}/gfs.t${FC}z.pgrb2b.0p25.f00${t}               # ~230 Mb : GFSb 0.25   iwf = 22
  wget ${WGETOPT} ${GDASROOT_remote}/gdas.t${FC}z.pgrb2.0p25.f00${t}              # ~490 Mb : GDAS 0.25   iwf = 22
  wget ${WGETOPT} ${HRRRAKROOT_remote}/hrrr.t${FC}z.wrfprsf0${t}.ak.grib2         # ~480 Mb : HRRR (3km)  iwf = 16
  wget ${WGETOPT} ${HRRRCONROOT_remote}/hrrr.t${FC}z.wrfprsf0${t}.grib2           # ~420 Mb : HRRR (3km)  iwf = 15

  t=$(($t+${FCincr}))
done

FCincr=3
t=0
while [ "$t" -le "$FCend" ]; do
  wget ${WGETOPT} ${ECMWF_remote}/${YYYYMMDD}000000-${t}h-oper-fc.grib2    # ~130 Mb : ECMWF 0.25 iwf = 34
  wget ${WGETOPT} ${GFSROOT_remote}/gfs.t${FC}z.pgrb2.0p50.f00${t}        # ~155 Mb : GFS 0.50   iwf = 20
  wget ${WGETOPT} ${GFSROOT_remote}/gfs.t${FC}z.pgrb2.1p00.f00${t}        #  ~43 Mb : GFS 1.00   iwf = 21
  wget ${WGETOPT} ${GFSROOT_remote}/gfs.t${FC}z.pgrb2full.0p50.f00${t}    # ~220 Mb : GFS 0.50   iwf = 20

  t=$(($t+${FCincr}))
done

