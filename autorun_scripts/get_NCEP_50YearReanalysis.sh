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

#  Script that get NCEP wind files for the year specified.  
#  This script is run at the beginning of the new year, to complete the NCEP record of
#  the previous year's wind files.  But it can also be run to get the wind files for
#  any previous year.  This script is invoked by typing:
#    ./get_NCEP_50YearReanalysis.sh $year
#  where $year is the year you want to get.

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
  echo "Usage: get_NCEP_50YearReanalysis.sh YYYY"
  echo "             YYYY       = year"
  exit 1
else
  YYYY=$1
   echo "year=$YYYY"
fi

SERVER="https://www.esrl.noaa.gov/psd/thredds/fileServer/Datasets/ncep.reanalysis/pressure"

WGETOPT="--tries=50"
# If you get a certificate error, update your system's trusted root certificates
#  sudo dnf install ca-certificates
#  sudo update-ca-trust
# Or you can disable certificate checking as a wget options (not recommended)
#WGETOPT="--no-check-certificate --tries=50"

echo "------------------------------------------------------------"
echo "running get_NCEP_50YearReanalysis.sh for year $1"
echo `date`
echo "------------------------------------------------------------"
t0=`date`

rc=0
NCEPDATAHOME="${WINDROOT}/NCEP"
install -d ${NCEPDATAHOME}
if [[ $? -ne 0 ]] ; then
   echo "Error:  Download directory ${NCEPDATAHOME} cannot be"
   echo "        created or has insufficient write permissions."
   rc=$((rc + 1))
   exit $rc
fi

#******************************************************************************
#START EXECUTING

#go to correct directory
cd ${NCEPDATAHOME}/dbuffer

var=( air hgt omega shum uwnd vwnd )
for (( i=0;i<=5;i++))
do
  INFILE="${var[i]}.${YYYY}.nc"
  fileURL="${SERVER}/${fileURL}"
  echo "wget ${WGETOPT} ${fileURL}"
  time wget ${WGETOPT} ${fileURL}
  mv ${NCEPDATAHOME}/dbuffer/${var[i]}.${YYYY}.nc ${NCEPDATAHOME}/${YYYY}/${var[i]}.${YYYY}.nc       #overwrite older file
done


echo "finished downloading NCEP wind files"
t1=`date`
echo "download start: $t0"
echo "download   end: $t1"
echo "Checking files for valid values and time steps"
${USGSROOT}/bin/MetCheck 25 2 ${NCEPDATAHOME} ${y}
if [[ $? -eq 0 ]]; then
   cat MetCheck_log.txt >> ${NCEPDATAHOME}/${y}/${validlist}
fi
echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
echo "finished get_NCEP_50YearReanalysis.sh $YYYY"
echo `date`
echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
