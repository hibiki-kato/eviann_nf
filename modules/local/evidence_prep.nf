nextflow.enable.dsl = 2

// Small preparation steps that original eviann.sh performs before evidence
// alignment. Keeping them isolated makes the defaults easy to audit and keeps
// species-specific assumptions out of the workflow.

process COMPUTE_MAX_INTRON {
  // eviann.sh: if MAX_INTRON <= 1, derive it from genome N50 and ploidy:
  // sqrt(n50 / 1000 / ploidy * 2) * 1000, floored at 100000.
  label 'local_only'
  input:
    path genome
    val  requested_max_intron
    val  ploidy
  output:
    path "max_intron.txt", emit: max_intron

  script:
  """
  REQUESTED="${requested_max_intron}"
  if [ -n "\$REQUESTED" ] && [ "\$REQUESTED" -gt 1 ] 2>/dev/null; then
    printf '%s\n' "\$REQUESTED" > max_intron.txt
  else
    cat ${genome} <(echo "") \
      | perl ${params.eviann_src}/ufasta.pl n50 -S \
      | perl -ane '\$p=int('${ploidy}'); \$p=2 if(\$p<=0); \$m=int(sqrt(\$F[1]/1000/\$p*2)*1000); \$m=100000 if(\$m<100000); print "\$m\n";' \
      > max_intron.txt
  fi
  """
}

process DEDUPLICATE_PROTEINS {
  // eviann.sh deduplicates identical protein sequences before miniprot and
  // replaces ':' in headers with '_' so downstream attribute parsing remains
  // stable.
  label 'local_only'
  input:
    path proteins
  output:
    path "proteins.uniq.faa", emit: proteins_uniq

  script:
  """
  cat ${proteins} \
    | perl ${params.eviann_src}/ufasta.pl one \
    | awk '{if(\$0 ~ /^>/){header=\$1}else{print header,\$1}}' \
    | sort -S 10% -k2,2 \
    | uniq -f 1 \
    | awk '{print \$1"\\n"\$2}' \
    | tr ':' '_' \
    > proteins.uniq.faa.tmp
  mv proteins.uniq.faa.tmp proteins.uniq.faa
  """
}
