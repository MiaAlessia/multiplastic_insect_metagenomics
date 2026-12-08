#!/usr/bin/perl
use 5.010;

$threads = @ARGV[0];
$sample_names = @ARGV[1];
$MAG_names = @ARGV[2];

# Sort files and get coverage information
$sample_count = 0;
open($in, '<', $sample_names);
while(<$in>) {
  chomp;
  system("samtools sort -@ $threads -m 4G $_.bam > $_.sorted.bam");
  system("samtools coverage $_.sorted.bam > $_.coverage.txt");
  system("sort $_.coverage.txt > $_.coverage.sorted.txt");
  $sample_count++;
}
close($in);

# Combine coverage files
open($in, '<', $sample_names);
while(<$in>) {
  chomp;
  if($. == 1) {
    system("cut -f1,3,4 $_.coverage.sorted.txt | sed 's/numreads/$_/' > MAG_coverage.txt");
  }
  else{
    system("cut -f4 $_.coverage.sorted.txt | sed 's/numreads/$_/' > temp.txt");
    system("paste MAG_coverage.txt temp.txt > temp2.txt");
    system("mv temp2.txt MAG_coverage.txt");
    system("rm temp.txt");
  }
}
close($in);

# Get toal read counts
open($in, '<', $sample_names);
while(<$in>) {
  chomp;
  $file_name = $_ . '.bowtie2-output.txt';
  say($file_name);
  open($in2, '<', $file_name);
  while(<$in2>) {
    if($. == 1) {
      @line = split(' ', $_);
      @line[0] = @line[0] * 2;
      push(@read_count, @line[0]);
    }
  }
  close($in2);
}
close($in);

# Get MAG read depth and convert to average depth per million reads
$output = 'MAG_abundances_depth.txt';
system("tail -1 MAG_coverage.txt | sed 's/\#rname/MAG_name/' | sed 's/\tendpos//' > MAG_abundances_depth.txt");
open($in, '<', $MAG_names);
while(<$in>) {
  chomp;
  $MAG = $_;
  @total_reads = (0) x $sample_count;
  @total_length = (0) x $sample_count;
  open($in2, '<', 'MAG_coverage.txt');
  while(<$in2>) {
    if(/$MAG/) {
      @line = split("\t", $_);
      for($m = 1; $m <= $sample_count; $m++) {
        @total_reads[$m-1] = (@line[$m+1]) + @total_reads[$m-1];
        @total_length[$m-1] = @total_length[$m-1] + @line[1];
      }
    }
  }
  close($in2);
  @averages = (0) x $sample_count;
  open($out, '>>', $output);
  print $out ($MAG);
  $test = scalar(@read_count);
  for($m = 1; $m <= scalar(@read_count); $m++) {
    $depth = @total_reads[$m-1] * 150 / @total_length[$m-1];
    @averages[$m-1] = 1000000 * $depth / @read_count[$m-1];
    print $out ("\t@averages[$m-1]");
  }
  print $out ("\n");
  close($out);
}

