nextflow.enable.dsl = 2

// Transcript cleanup before the first protein/RNA combine. This mirrors the
// block in eviann.sh that fixes missing/misoriented strands and removes
// problematic single-exon transcripts before WAM training starts.

process CLEAN_TRANSCRIPT_ORIENTATION_AND_OVERLAPS {
  label 'bigmem'
  input:
    path merged_gtf
    path palign_fixed
    val  genome_prefix
  output:
    path "cleaned.gtf", emit: cleaned_gtf

  script:
  """
  ${params.tools.gffcompare} -T -o ${genome_prefix}.protref -r ${palign_fixed} ${merged_gtf}

  ${params.tools.gffread} --tlf ${merged_gtf} \
    | perl -F'\\t' -ane 'next if(\$F[6] eq ".");if(\$F[8]=~/exonCount=1;/){\$ori=(\$F[6] eq "+")?"-":"+";print join("\\t",@F[0..5])."\\t\$ori\\t\$F[7]\\t\$F[8]"}' \
    | ${params.tools.gffread} -T > merged.rev.gtf.tmp
  mv merged.rev.gtf.tmp merged.rev.gtf

  ${params.tools.gffcompare} -T -o ${genome_prefix}.protref.rev -r ${palign_fixed} merged.rev.gtf
  perl -F'\\t' -ane '{if(\$F[8]=~/transcript_id "(\\S+)";.+ class_code "(=|k)";/){print "\$1\\n"}}' ${genome_prefix}.protref.rev.annotated.gtf > misoriented_transcripts.txt

  perl -F'\\t' -ane 'BEGIN{
      open(FILE,"misoriented_transcripts.txt");
      while(\$line=<FILE>){chomp(\$line);\$misoriented{\$line}=1;}
    }{
      \$ori{\$1}=\$F[6] if(\$F[2] eq "transcript" && \$F[8]=~/^transcript_id "(\\S+)"; gene_id/);
    }END{
      open(FILE,"${merged_gtf}");
      while(\$line=<FILE>){
        chomp(\$line);
        @f=split(/\t/,\$line);
        \$f[8] =~ /transcript_id "(\\S+)";/;
        my \$id = \$1;
        \$f[6] = (\$f[6] eq "+") ? "-" : "+" if(defined(\$misoriented{\$id}));
        \$f[6] = \$ori{\$id} if(defined(\$ori{\$id}) && \$f[6] eq ".");
        print join("\\t",@f)."\\n" unless(\$f[6] eq ".");
      }
    }' ${genome_prefix}.protref.annotated.gtf > cleaned.stranded.gtf

  ${params.tools.gffread} --tlf cleaned.stranded.gtf \
    | grep 'exonCount=1;' \
    | ${params.tools.gffread} -T > single_exon.gtf.tmp || true
  mv single_exon.gtf.tmp single_exon.gtf

  ${params.tools.gffread} -U cleaned.stranded.gtf > multi_exon.gtf
  ${params.tools.gffcompare} -T -r multi_exon.gtf single_exon.gtf -o sex

  ${params.tools.gffread} -T multi_exon.gtf \
    <(${params.tools.gffread} -T --ids <(perl -F'\\t' -ane '{if(\$F[2] eq "transcript"){if(\$F[8]=~/transcript_id "(\\S+)";(.+); class_code "(e|m|i|p|u|x)";/){print "\$1\\n"}}}' sex.annotated.gtf) single_exon.gtf) \
    > cleaned.gtf.tmp
  mv cleaned.gtf.tmp cleaned.gtf
  """
}
