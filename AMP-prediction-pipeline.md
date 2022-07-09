See:
* https://github.com/IrinaBabkina/Antimicrobial_peptide
* https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0155304

***

Softwares
- Emboss Pepstats:
   - Length < 50mer
   - Charge positive
   - Isoelectric point pI 8 <pI < 12
-  AMPA 


***

The first step is filter our transcripts in order to keep only those with a maximum length of 50mer. The script **extractfasta.pl** is:
```{bash}
#!/usr/bin/perl
use strict;
use warnings;
my ($infile, $minlen, $maxlen) = @ARGV;
{
local $/=">";
while(<$infile>) {
chomp;
next unless /\w/;
my @keep = split /\n/;
my $header = shift @keep;
my $seqlen = length join "", @keep;
if($seqlen >= $minlen){
print ">$_";
}
}
local $/="\n";
}
exit;
``` 
Run it in terminal as:
```{bash}
perl extractfasta.pl input.fasta <minlen> <maxlen> > output.fasta
```





