#!/usr/bin/perl

`git pull`;

$thisdate = '';
open (FC, "cover-page.tex") || die ("Cannot open File: cover-page.tex\n");
while (<FC>) {
  if (/Date: +(\S+) /) {
    $thisdate = $1;
    print "Date: $thisdate\n";
    last;
  }
}

close (FC);
if (! $thisdate) {die ("Date not found in: cover-page.tex\n");}

`python3 generate_tex_for_pipe_commands.py`;
`pdflatex tao`;

$file = "tao_template.html";
open (F_IN, $file) || die ("Cannot open File: $file\n");

open (F_OUT, ">basic_tao.html") || die ("Cannot open basic_tao.html file\n");
print "Manual: tao-manual-$thisdate\n";

while (<F_IN>) {
  s/DDD/$thisdate/g;
  print (F_OUT);
}

close (F_IN);
close (F_OUT);

`mv basic_tao.html /nfs/classe/www/html/bmad/`;
`cp tao.pdf /nfs/classe/www/html/bmad/tao-manual-$thisdate.pdf`;
`python3 generate_tex_for_pipe_commands.py`
