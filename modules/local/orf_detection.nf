nextflow.enable.dsl = 2

// C1: ORF Detection (transcripts with no protein match)
// eviann.sh L791-804. Each external tool call (gffread, TransDecoder,
// makeblastdb, blastp) now lives in its own shared process
// (gffread_utils.nf / transdecoder_utils.nf / blast_utils.nf) — this file
// keeps only the perl glue that merges TransDecoder's calls back onto
// u.gff's exon structure.

process FILTER_NONINTERNAL_ORFS {
  // eviann.sh L801: drop ORF_type:internal calls before merging.
  label 'local_only'
  input:
    path transdecoder_gff3
  output:
    path "noninternal.gff3", emit: noninternal

  script:
  """
  awk -F '\\t' 'BEGIN{flag=0}{if(\$3=="gene"){if(\$9!~/ORF type:internal/){flag=1}else{flag=0}}if(flag){print}}' ${transdecoder_gff3} > noninternal.gff3
  """
}

process ADD_CDS_TO_UGFF {
  // eviann.sh L801-804: add_cds_to_gff.pl merges TransDecoder calls onto
  // u.gff, then mRNA records are renamed to gene (gffread -C is the
  // shared GFFREAD_C process, called from main.nf before this).
  label 'local_only'
  input:
    path noninternal
    path u_gff
  output:
    path "u.cds.unformatted.gff", emit: u_cds_unformatted

  script:
  """
  perl ${params.eviann_src}/add_cds_to_gff.pl ${noninternal} ${u_gff} > u.cds.unformatted.gff
  """
}

process RENAME_MRNA_TO_GENE {
  // eviann.sh L803: perl -F'\t' -ane '$F[2]="gene" if($F[2] eq "mRNA")...'
  label 'local_only'
  input:
    path coding_gff   // output of shared GFFREAD_C on u.cds.unformatted.gff
  output:
    path "u.cds.gff", emit: u_cds_gff

  script:
  """
  perl -F'\\t' -ane '\$F[2]="gene" if(\$F[2] eq "mRNA");print join("\\t",@F);' ${coding_gff} > u.cds.gff
  """
}
