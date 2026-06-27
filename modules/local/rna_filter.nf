nextflow.enable.dsl = 2

// B1: RNA Transcript Filter
// filter_by_score.pl does NOT take CLI args for its data files — it reads
// $prefix.num_introns.txt, $prefix.transcript_splice_scores.txt and
// $prefix.reliable_transcripts_proteins.txt from its *working directory*
// by convention (filter_by_score.pl L4-26). We stage them under exactly
// those names so the unmodified script finds them.
// gffread --tlf / -T formatting is done by the shared GFFREAD_TLF_PLAIN /
// GFFREAD_T processes in main.nf, not inlined here.
//

process DERIVE_UTRS_AND_CDS_FROM_K {
  label 'local_only'
  input:
    path k_gff
  output:
    path "utrs.gff", emit: utrs_gff
    path "cds.gff",  emit: cds_gff

  script:
  """
  perl ${params.eviann_src}/extract_utr_transcripts.pl 0 < ${k_gff} > utrs.gff.tmp
  mv utrs.gff.tmp utrs.gff

  perl -F'\\t' -ane '{
      if(\$F[2] eq "mRNA"){
        \$protid="\$2:\$1" if(\$F[8]=~/EvidenceProteinID=(\S+);EvidenceTranscriptID=(\S+);StartCodon=/);
      }elsif(\$F[2] eq "CDS"){
        \$F[8]="Parent=\$protid\n";
        print join("\t",@F);
        \$F[2]="exon";
        print join("\t",@F);
      }
    }' ${k_gff} \
    | ${params.tools.gffread} -F \
    | perl -F'\\t' -ane '\$F[2]="gene" if(\$F[2] eq "transcript");print join("\t",@F) unless \$F[0] =~ /^#/;' \
    > cds.gff.tmp
  mv cds.gff.tmp cds.gff
  """
}

process TRIM_READTHROUGH_EXONS_FOR_SCORE {
  label 'bigmem'
  input:
    path cleaned_gtf
    path palign_fixed
    path utrs_gff
    path cds_gff
    val  genome_prefix
  output:
    path "score_input.tlf.gff", emit: score_input_tlf

  script:
  """
  ${params.tools.gffcompare} -T -r ${palign_fixed} ${utrs_gff} -o ${genome_prefix}.readthrough1
  ${params.tools.gffcompare} -T -r ${cds_gff} ${utrs_gff} -o ${genome_prefix}.readthrough2

  cat \
    <(perl -F'\\t' -ane '{if(\$F[2] eq "transcript"){\$flag=0;if(\$F[8]=~/^transcript_id "(\\S+)";(.+)class_code "="/){@f=split(/:/,\$1);\$suffix=substr(\$f[-1],-2);\$tid="\$f[0].\$suffix:\$f[1]:".substr(\$f[2],0,-3); \$F[8]="transcript_id \\\"\$tid\\\"; gene_id \\\"\$tid\\\"";\$flag=1;print join("\\t",@F),"\\n"}}elsif(\$F[2] eq "exon" && \$flag){\$F[8]="transcript_id \\\"\$tid\\\"; gene_id \\\"\$tid\\\"";print join("\\t",@F),"\\n"}}' ${genome_prefix}.readthrough1.annotated.gtf) \
    <(cat \
        <(perl ${params.eviann_src}/detect_readthrough_exons.pl ${palign_fixed} < ${genome_prefix}.readthrough1.annotated.gtf) \
        <(perl ${params.eviann_src}/detect_readthrough_exons.pl ${cds_gff} < ${genome_prefix}.readthrough2.annotated.gtf) \
      | sort -S 5% \
      | uniq \
      | perl ${params.eviann_src}/remove_readthrough_exons.pl ${cleaned_gtf}) \
    | ${params.tools.gffread} --tlf > score_input.tlf.gff.tmp
  mv score_input.tlf.gff.tmp score_input.tlf.gff
  """
}

process BUILD_RELIABLE_TRANSCRIPTS_LIST {
  label 'local_only'
  input:
    path protref_annotated
  output:
    path "reliable_transcripts_proteins.txt", emit: reliable_list

  script:
  """
  perl -F'\\t' -ane '{if(\$F[8] =~ /^transcript_id "(\\S+)"; gene_id "(\\S+)"; xloc "(\\S+)"; cmp_ref "(\\S+)"; class_code "(k|=|c)"; tss_id/){print "\$1 \$4 \$5\\n"}}' ${protref_annotated} > reliable_transcripts_proteins.txt
  """
}

process FILTER_BY_SCORE {
  label 'bigmem'
  input:
    path merged_gtf_tlf
    path scores
    path num_introns
    path reliable_list
    val  genome_prefix
  output:
    path "spliceFiltered.raw.gff", emit: splice_filtered_raw
    path "WAM_THRESHOLD.txt",      emit: wam_threshold

  script:
  """
  cp ${scores}        ${genome_prefix}.transcript_splice_scores.txt
  cp ${num_introns}   ${genome_prefix}.num_introns.txt
  cp ${reliable_list} ${genome_prefix}.reliable_transcripts_proteins.txt

  perl ${params.eviann_src}/filter_by_score.pl ${genome_prefix} < ${merged_gtf_tlf} \
    1>spliceFiltered.raw.gff 2>WAM_THRESHOLD.txt
  """
}
