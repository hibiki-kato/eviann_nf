nextflow.enable.dsl = 2

process TRANSDECODER_LONGORFS {
  label 'bigmem'
  input:
    path transcripts_fasta
    val  min_orf
  output:
    path "${transcripts_fasta}.transdecoder_dir", emit: longorfs_dir
    path "${transcripts_fasta}.transdecoder_dir/longest_orfs.pep", emit: longest_orfs_pep
  script:
  """
  if [ ! -s ${transcripts_fasta} ]; then
    mkdir -p ${transcripts_fasta}.transdecoder_dir
    : > ${transcripts_fasta}.transdecoder_dir/longest_orfs.pep
    exit 0
  fi
  ${params.tools.transdecoder_longorfs} -m ${min_orf} -S -t ${transcripts_fasta}
  mkdir -p ${transcripts_fasta}.transdecoder_dir
  touch ${transcripts_fasta}.transdecoder_dir/longest_orfs.pep
  """
}

process TRANSDECODER_PREDICT {
  label 'bigmem'
  input:
    path transcripts_fasta
    path longorfs_dir
    path blastp_hits
  output:
    path "${transcripts_fasta}.transdecoder.gff3", emit: gff3
    path "${transcripts_fasta}.transdecoder.bed",  emit: bed
    path "${transcripts_fasta}.transdecoder.cds",  emit: cds
    path "${transcripts_fasta}.transdecoder.pep",  emit: pep
  script:
  """
  ${params.tools.transdecoder_predict} -t ${transcripts_fasta} --single_best_only --retain_blastp_hits ${blastp_hits}
  touch ${transcripts_fasta}.transdecoder.gff3 ${transcripts_fasta}.transdecoder.bed ${transcripts_fasta}.transdecoder.cds ${transcripts_fasta}.transdecoder.pep
  """
}
