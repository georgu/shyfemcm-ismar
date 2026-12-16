#!/bin/sh
#
# converts .f files to .f90 files
# with -gitmv renames the files with git
#
#---------------------------------------------

gitmv="NO"
if [ "$1" = "-gitmv" ]; then
  gitmv="YES"
  shift
fi

if [ $# -eq 0 ]; then
  echo "Usage: f2f90.sh [-gitmv] file(s).f"
  exit 0
fi

#---------------------------------------------

F2F90()
{
  file=$1
  name=$( basename $file .f )
  if [ $name.f != $file ]; then
    echo "*** not a .f file or not in actual directory: $file"
    exit 1
  fi

  f2f90.pl $file > $name.new.f90
  mkdir -p tmp
  cp $file tmp/$name.save.f

  if [ $? -ne 0 ]; then
    echo "*** some error occured... fix and rerun"
    exit 3
  elif [ $gitmv = "YES" ]; then
    echo "  $file -> $name.f90"
    mv -f $name.new.f90 $file
    git mv $file $name.f90
  fi
}

#---------------------------------------------

for file in $*
do
  echo $file
  F2F90 $file
done

#---------------------------------------------

