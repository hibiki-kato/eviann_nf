nextflow.enable.dsl = 2

// A2: Intron Chain Match
// eviann.sh L529/568: gffcompare comparing the merged RNA transcripts
// against the protein alignment. Class code "=" means exact intron-chain
// match, "k" means contains, etc.
process GFFCOMPARE_RNA_PROTEIN {
  label 'bigmem'
  input:
    path merged_gtf
    path palign_fixed
  output:
    path "protref.annotated.gtf", emit: protref_annotated

  script:
  """
  ${params.tools.gffcompare} -T -o protref -r ${palign_fixed} ${merged_gtf}
  """
}

process FILTER_PALIGN_BY_CLASS_CODE {
  // eviann.sh L581: the --annotated input to COMBINE_FIRST_PASS.
  // filter_by_class_code.pl is eviann's own script (pure perl, kept as
  // its own process); the trailing `gffread -F` is the shared
  // GFFREAD_FORMAT process, called from main.nf on this output.
  label 'local_only'
  input:
    path palign_fixed
    path protref_annotated
  output:
    path "palign.classfiltered.gff", emit: classfiltered
  script:
  """
  cat ${palign_fixed} | perl ${params.eviann_src}/filter_by_class_code.pl ${protref_annotated} > palign.classfiltered.gff
  """
}
