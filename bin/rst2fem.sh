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

Error()
{
  local text=$1

  echo "${red}$text${normal}"
  Usage
}

CheckFile()
{
  local file=$1
  local what=$2

  [ -z "$file" ] && die "*** no file given"
  if [ ! -f $file ]; then
    local text=$file
    [ -n "$what" ] && text="$text (should be $what)"
    echo "${red}$text${normal}"
    die "*** no such file: $file"
    #echo "*** no such file: $file"
    #exit 3
  fi
}

#------------------------------------------------
# check files and parameters
#------------------------------------------------

#echo "running script rst2fem.sh from directory $shybin"

. $shybin/bashutil.sh
. $shybin/colors.sh

if [ $# -ne 3 ]; then
  Usage
fi
if [ ! -f $simulation.rst ]; then
  Error "*** cannot find simulation file $simulation.rst"
fi
if [ ! -f $basin.bas ]; then
  Error "*** cannot find basin file $basin.bas"
fi
if [ ! -f $basin.grd ]; then
  Error "*** cannot find grid file $basin.grd"
fi
if [ -z "$dxy" ]; then
  Error "*** no grid spacing for regular grid given"
fi

#------------------------------------------------
# create shy files and split them into separate variables
#------------------------------------------------

option="-quiet"
$shybin/rst2shy $option $simulation.rst $basin.bas
[ $? -ne 99 ] && die "error running rst2fem"
ok "successful running of rst2shy"
CheckFile $simulation.hydro.shy
CheckFile $simulation.ts.shy

Delete_files zeta.shy velx.shy vely.shy temp.shy salt.shy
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
ok "Successful completion of rst2fem"

#------------------------------------------------
# end of routine
#------------------------------------------------

