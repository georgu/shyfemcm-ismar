#!/usr/bin/perl -w -s

#------------------------------------------------------------------------
#
#    Copyright (C) 1985-2020  Georg Umgiesser
#
#    This file is part of SHYFEM.
#
#------------------------------------------------------------------------

use lib ("$ENV{SHYFEMDIR}/lib/perl","$ENV{HOME}/shyfem/lib/perl");

use grd;
use strict;

#---------------------------------------------------- options -----------

$::dxy = 0 unless $::dxy;
$::dim = 0 unless $::dim;
$::minmax = 0 unless $::minmax;
$::help = 0 unless $::help;
$::h = 0 unless $::h;

#---------------------------------------------------- help -----------

if( $::help or $::h ) {
  FullUsage();
}

unless( $ARGV[0] ) {
  Usage();
}

#---------------------------------------------------- compute -----------

while( my $file = shift @ARGV ) {

  my $grid = new grd;
  $grid->{verbose} = 0;

  $grid->readgrd($file);				#FEM grid

  my $elems = $grid->get_elems();
  my $ne = scalar values %$elems;
  my $nodes = $grid->get_nodes();
  my $nn = scalar values %$nodes;
  my $lines = $grid->get_lines();
  my $nl = scalar values %$lines;

  my ($xmin,$ymin,$xmax,$ymax) = $grid->get_xy_minmax();

  my $ng = compute_grade($grid);

  if( $::dim ) {
    print "nkn = $nn  nel = $ne  ngr = $ng\n";
  } elsif( $::dxy ) {
    compute_regextent($grid,$::dxy);
  } elsif( $::minmax ) {
    print "$xmin $ymin $xmax $ymax\n";
  } else {
    print "$file:  nodes $nn  elems $ne  lines $nl  grade $ng\n";
  }

}

sub compute_grade {

  my $grid = shift;

  my $grades = {};

  my $elems = $grid->get_elems();

  foreach my $elem (values %$elems) {
    my $vert = $elem->{vert};
    my $nold = $vert->[-1];
    foreach my $n (@$vert) {
      insert_grade($grades,$n,$nold);	# inserts connections into hash
      $nold = $n;
    }
  }

  my $ng = 0;
  foreach my $node (keys %$grades) {
    my $nlist = $grades->{$node};
    my $n = compute_grade_size($nlist);
    $ng = $n if $n > $ng;
  }

  return $ng;
}
      
sub insert_grade {

  my ($rhash,$n1,$n2) = @_;

  my $ra1 = $rhash->{$n1};
  unless( $ra1 ) {
    $ra1 = $rhash->{$n1} = [];
  }
  push(@$ra1,$n2);
 
  my $ra2 = $rhash->{$n2};
  unless( $ra2 ) {
    $ra2 = $rhash->{$n2} = [];
  }
  push(@$ra2,$n1);
}

sub compute_grade_size {	# eliminates double entries and returns size

  my $ra = shift;

  my @a = sort @$ra;
  my $na = @a;

  my $n = 1;
  for ( my $i=1; $i<$na; $i++ ) {
    $n++ if $a[$i-1] != $a[$i];
  }

  return $n;
}

sub compute_regextent {

  my ($grid,$dxy) = @_;

  my ($dx,$dy);

  my @dxy = split(',',$dxy);

  my $n = @dxy;
  if( $n == 1 ) {
    $dx = $dxy;
    $dy = $dxy;
  } elsif( $n == 2 ) {
    $dx = $dxy[0];
    $dy = $dxy[1];
  } else {
    die "*** error in specifying -dxy: $dxy\n";
  }

  my ($xmin,$ymin,$xmax,$ymax) = $grid->get_xy_minmax();

  my $x0 = int($xmin/$dx)*$dx;
  my $y0 = int($ymin/$dy)*$dy;
  $x0 -= $dx if $x0 > $xmin;
  $y0 -= $dy if $y0 > $ymin;

  my $nx = int( 2 + ($xmax - $xmin) / $dx );
  my $x1 = $x0 + ($nx-1)*$dx;
  $nx++ if $x1 < $xmax;
  $x1 = $x0 + ($nx-1)*$dx;

  my $ny = int( 2 + ($ymax - $ymin) / $dy );
  my $y1 = $y0 + ($ny-1)*$dy;
  $ny++ if $y1 < $ymax;
  $y1 = $y0 + ($ny-1)*$dy;

  die "*** internal error: $x0,$xmin,$xmax,$x1\n" if $x0>$xmin or $xmax>$x1;
  die "*** internal error: $y0,$ymin,$ymax,$y1\n" if $y0>$ymin or $ymax>$y1;

  print STDERR "grid size: nx = $nx  ny = $ny\n";
  print "$dx,$dy,$x0,$y0,$x1,$y1\n";
}

#-------------------------------------------------- usage -----------

sub Usage {
  print STDERR "grd_info.pl [-h|-help] [-options] grd-file\n";
  exit 0;
}

sub FullUsage {
  print STDERR "grd_info.pl [-h|-help] [-options] grd-file\n";
  print STDERR "    -h|-help         this help\n";
  print STDERR "    -dim             dimension of grd-file\n";
  print STDERR "    -minmax          min/max of grd-file\n";
  print STDERR "    -dxy=dx[,dy]     make regstring for regular domain\n";
  exit 0;
}


$::dxy = 0 unless $::dxy;
$::dim = 0 unless $::dim;
$::minmax = 0 unless $::minmax;
$::help = 0 unless $::help;
$::h = 0 unless $::h;
