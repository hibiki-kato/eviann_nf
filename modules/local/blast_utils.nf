nextflow.enable.dsl = 2

process MAKEBLASTDB_PROT {
  label 'local_only'
  input:
    path fasta
    val  db_name
  output:
    path "${db_name}.p*", emit: db
  script:
  """
  if [ -s ${fasta} ]; then
    ${params.tools.makeblastdb} -in ${fasta} -input_type fasta -dbtype prot -out ${db_name}
  else
    printf '>__empty_blastdb__\nM\n' > empty_db.faa
    ${params.tools.makeblastdb} -in empty_db.faa -input_type fasta -dbtype prot -out ${db_name}
  fi
  """
}

process BLASTP {
  label 'bigmem'
  input:
    path query
    path db_files     // the *.p?? files from MAKEBLASTDB_PROT
    val  db_name
  output:
    path "blastp.out", emit: hits
  script:
  """
  if [ ! -s ${query} ]; then
    : > blastp.out
    exit 0
  fi
  ${params.tools.blastp} -query ${query} -db ${db_name} \
    -max_target_seqs 1 -outfmt 6 -evalue 0.000001 -num_threads ${task.cpus} > blastp.out
  """
}
