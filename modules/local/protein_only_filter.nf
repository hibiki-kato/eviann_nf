nextflow.enable.dsl = 2

// B2 consumer #2 / feeds into C2 final pass: protein-only loci (no RNA
// transcript matched them at all) get the SAME WAM PWMs scored against
// them directly, as a sanity check that the protein alignment implies
// real splice sites. eviann.sh L749-787.
// The gffread --cluster-only step is the shared GFFREAD_CLUSTER process
// (main.nf); readthrough detection reuses modules/combine.nf's
// DETECT_READTHROUGHS, since it's the exact same eviann script call.

process SCORE_UNUSED_PROTEINS {
  label 'bigmem'
  input:
    path unused_proteins_gff
    path genome
    path model_dir
    path model_manifest
  output:
    path "protein_splice_scores.txt", emit: scores
    path "unused_as_transcript.gff",  emit: unused_as_transcript

  script:
  """
  perl -F'	' -ane '\$F[2]="transcript" if(\$F[2] eq "gene");print join("	",@F);' ${unused_proteins_gff} > unused_as_transcript.gff

  python3 ${projectDir}/scripts/score_transcripts_with_cnn.py     --transcripts-gff unused_as_transcript.gff     --genome ${genome}     --model-manifest ${model_manifest}     --output protein_splice_scores.txt     --device ${params.cnn_device}     --batch-size ${params.cnn_batch_size}     2>/dev/null
  """
}

process FILTER_UNUSED_PROTEINS_BY_SCORE {
  label 'local_only'
  input:
    path unused_proteins_gff
    path scores
    path num_introns
    path wam_threshold_file
    val  wam_threshold_override
  output:
    path "unused_proteins.spliceFiltered.gff", emit: splice_filtered

  script:
  """
  NUM_INTRONS=\$(cat ${num_introns})
  WAM_THRESHOLD="${wam_threshold_override}"
  if [ -z "\$WAM_THRESHOLD" ]; then
    WAM_THRESHOLD=\$(cat ${wam_threshold_file})
  fi
  perl -F'\\t' -ane '
    BEGIN{
      \$index = 2;
      \$index++ if('"\$NUM_INTRONS"' >= 1024);
      \$index++ if('"\$NUM_INTRONS"' >= 4096);
      open(FILE,"${scores}");
      while(\$line=<FILE>){
        chomp(\$line);
        @f=split(/\\s+/,\$line);
        \$score{\$f[0]}=\$f[\$index];
        \$ex_score{\$f[0]}=\$f[1];
      }
    }{
      if(\$F[2] eq "gene"){
        \$id=\$1 if(\$F[8] =~ /^ID=(\\S+);geneID/);
        \$flag=(\$id =~/_EXTERNAL\$/ || (\$score{\$id} > '"\$WAM_THRESHOLD"' && \$ex_score{\$id} > '"\$WAM_THRESHOLD"')) ? 1 : 0;
      }
      print if(\$flag);
    }' ${unused_proteins_gff} > unused_proteins.spliceFiltered.gff.tmp

  mv unused_proteins.spliceFiltered.gff.tmp unused_proteins.spliceFiltered.gff
  """
}

process DETECT_UNUSED_PROTEIN_READTHROUGHS {
  label 'bigmem'
  input:
    path unused_proteins_splicefiltered
    path genome
  output:
    path "readthroughs.txt", emit: readthroughs

  script:
  """
  if [ ! -s ${unused_proteins_splicefiltered} ]; then
    : > readthroughs.txt
    exit 0
  fi

  ${params.tools.gffread} --cluster-only ${unused_proteins_splicefiltered} -g ${genome} -V \
    | perl ${params.eviann_src}/detect_readthroughs.pl \
    > readthroughs.txt
  """
}

process FILTER_UNUSED_PROTEINS_FINAL {
  label 'bigmem'
  input:
    path unused_proteins_splicefiltered
    path readthroughs
    path genome
    path k_gff
    path mito_ctg_list
  output:
    path "best_unused_proteins.gff", emit: best_unused_proteins

  script:
  """
  if [ ! -s ${unused_proteins_splicefiltered} ]; then
    : > best_unused_proteins.gff
    exit 0
  fi

  ${params.tools.gffread} --nids ${readthroughs} --cluster-only --tlf -g ${genome} -V ${unused_proteins_splicefiltered} > clustered.tlf.gff

  ${params.tools.gffread} -V -x /dev/stdout -g ${genome} ${unused_proteins_splicefiltered} | \
    perl ${params.eviann_src}/ufasta.pl one | \
    awk '{if(\$1 ~ /^>/){name=substr(\$1,2)}else{if(length(\$1)%3 == 0) names[\$1]=names[\$1]" "name}}END{for(a in names){n=split(names[a],b," ");print b[1]" "n}}' > name_table.txt

  cat clustered.tlf.gff | perl ${params.eviann_src}/filter_unused_proteins.pl \
    ${genome} \
    ${unused_proteins_splicefiltered} \
    name_table.txt \
    ${k_gff} \
    ${mito_ctg_list} \
    > best_unused_proteins.gff.tmp

  mv best_unused_proteins.gff.tmp best_unused_proteins.gff
  """
}
