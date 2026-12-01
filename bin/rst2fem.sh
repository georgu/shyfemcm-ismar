#!/bin/bash
#
#------------------------------------------------------------------------
#
#    Copyright (C) 1985-2026  Georg Umgiesser
#
#    This file is part of SHYFEM.
#
#------------------------------------------------------------------------
#
# routine to create initial conditions from restart file
#
# the initial conditions will be on a regular grid that covers the whole basin
# the files are in the fem format
# the grid spacing must be given, either as -dxy=dx or -dxy=dx,dy
# where dx and maybe dy is the grid size in meters or degrees
#
#------------------------------------------------

shybin="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"

simulation=$1
basin=$2
dxy=$3

#------------------------------------------------
# functions
#------------------------------------------------

Usage()
{
  echo "Usage: rst2fem.sh simulation basin dxy"
  echo "    simulation    name of simulation restart (without extension)"
  echo "                  (simulation.rst has to be provided)"
  echo "    basin         name of basin (without extension)"
  echo "                  (both basin.grd and basin.bas have to be provided)"
  echo "    dxy           grid spacing for regular grid"
  echo "                  (dxy can be either dx or dx,dy)"
  exit 1
}

CheckFile()
{
  local file=$1
  local what=$2

  [ -z "$file" ] && echo "*** no file given" && exit 1
  if [ ! -f $file ]; then
    echo "*** no such file: $file"
    [ -n "$what" ] && echo "   (should become $what)"
    exit 3
  fi
}

#------------------------------------------------
# check files and parameters
#------------------------------------------------

#echo "running script rst2fem.sh from directory $shybin"

if [ $# -ne 3 ]; then
  Usage
fi
if [ ! -f $simulation.rst ]; then
  echo "*** cannot find simulation file $simulation.rst"
  Usage
fi
if [ ! -f $basin.bas ]; then
  echo "*** cannot find basin file $basin.bas"
  Usage
fi
if [ ! -f $basin.grd ]; then
  echo "*** cannot find grid file $basin.grd"
  Usage
fi
if [ -z "$dxy" ]; then
  echo "*** no grid spacing for regular grid given"
  Usage
fi

#------------------------------------------------
# create shy files and split them into separate variables
#------------------------------------------------

$shybin/rst2shy $simulation.rst $basin.bas
CheckFile $simulation.hydro.shy
CheckFile $simulation.ts.shy

$shybin/shyelab -quiet -split $simulation.hydro.shy
CheckFile zeta.shy
CheckFile velx.shy
CheckFile vely.shy
$shybin/shyelab -quiet -split $simulation.ts.shy
CheckFile temp.shy
CheckFile salt.shy

#------------------------------------------------
# create the regular grid information
#------------------------------------------------

regstring=$( $shybin/grd/grd_info.pl -dxy=$dxy $basin.grd )
echo "using this regular string: $regstring"

#------------------------------------------------
# create fem files for initial conditions
# options are to expand the grid to be sure that all nodes have values
#------------------------------------------------

options="-quiet -out -outformat fem -reg $regstring -regexpand 0"

what=zeta
$shybin/shyelab $options $what.shy
CheckFile out.fem $what.fem
mv out.fem $what.fem

what=temp
$shybin/shyelab $options $what.shy
CheckFile out.fem $what.fem
mv out.fem $what.fem

what=salt
$shybin/shyelab $options $what.shy
CheckFile out.fem $what.fem
mv out.fem $what.fem

what=velx
$shybin/shyelab $options $what.shy
CheckFile out.fem $what.fem
mv out.fem $what.fem

what=vely
$shybin/shyelab $options $what.shy
CheckFile out.fem $what.fem
mv out.fem $what.fem

what=velocity
$shybin/femcombine -quiet velx.fem vely.fem
CheckFile out.fem $what.fem
mv out.fem $what.fem

#------------------------------------------------
# finalizing
#------------------------------------------------

echo "files zeta.fem, temp.fem, salt.fem, velocity.fem have been created"
echo "  these files can be used as initial conditions for a new simulation"

#------------------------------------------------
# end of routine
#------------------------------------------------

