nextflow.enable.dsl = 2

// B2: ML Training (Markov / WAM, eviann.sh calls it "hmms" but it is a
// positional Markov chain / weight-array model, not a true HMM).
// The positive/negative intron-extraction logic (eviann.sh L607-632 and
// L640-680) is inline perl embedded in eviann.sh itself, not a standalone
// script — so it is reproduced verbatim here rather than invented.
// gffread pre-formatting (-F --tlf / --tlf) is done by the shared
// GFFREAD_TLF / GFFREAD_TLF_PLAIN processes in main.nf, not inlined here.

process EXTRACT_POSITIVE_INTRONS {
  publishDir "${params.outdir}/markov_training", mode: 'copy'
  label 'local_only'
  input:
    path k_gff_tlf
  output:
    path "markov_positive_introns.tsv", emit: positive_introns
    path "markov_num_introns.txt",       emit: num_introns

  script:
  """
  perl -F'\\t' -ane 'BEGIN{\$n=1}{
      if(\$F[8]=~/^ID=(\\S+);exonCount=(\\S+);exons=(\\S+);CDS=(\\d+):(\\d+);(.+);EvidenceTranscriptID=(\\S+);StartCodon=(.+);Class==;Evidence=complete;/){
        \$tid=\$7;
        \$exons=\$3;
        @f=split(/-/,\$exons);
        for(\$i=1;\$i<\$#f;\$i++){
          (\$c1,\$c2)=split(/,/,\$f[\$i]);
          \$c2--;
          \$half_intron_size=(\$c2-\$c1)/2;
          if(\$F[6] eq "+"){
              \$don{"\$F[0]\\t\$c1\\t\$F[6]"}=\$half_intron_size;
              \$acc{"\$F[0]\\t\$c2\\t\$F[6]"}=\$half_intron_size;
          }else{
              \$don{"\$F[0]\\t\$c2\\t\$F[6]"}=\$half_intron_size;
              \$acc{"\$F[0]\\t\$c1\\t\$F[6]"}=\$half_intron_size;
          }
        }
      }
    }END{
      foreach \$k(sort keys %don){
        print "don\\t\$k\\t\$don{\$k}\\n";
      }
      foreach \$k(sort keys %acc){
        print "acc\\t\$k\\t\$acc{\$k}\\n";
      }
    }' ${k_gff_tlf} | tee >(wc -l > markov_num_introns.txt) > markov_positive_introns.tsv
  """
}

process EXTRACT_NEGATIVE_INTRONS {
  publishDir "${params.outdir}/markov_training", mode: 'copy'
  label 'local_only'
  input:
    path merged_gtf_tlf
    path junc_bed
  output:
    path "markov_negative_introns.tsv", emit: negative_introns

  script:
  """
  perl -F'\\t' -ane 'BEGIN{
      \$n=1;
    }{
      if(\$F[8]=~/^ID=(\\S+);exonCount=(\\S+);exons=(\\S+);/){
        \$tid=\$4;
        \$exons=\$3;
        @f=split(/-/,\$exons);
        for(\$i=1;\$i<\$#f;\$i++){
          (\$c1,\$c2)=split(/,/,\$f[\$i]);
          \$c2--;
          if(\$F[6] eq "+"){
            \$don{"\$F[0] \$c1 \$F[6]"}=1;
            \$acc{"\$F[0] \$c2 \$F[6]"}=1;
          }else{
            \$don{"\$F[0] \$c2 \$F[6]"}=1;
            \$acc{"\$F[0] \$c1 \$F[6]"}=1;
          }
        }
      }
    }END{
      open(FILE,"${junc_bed}");
      my %output=();
      while(\$line=<FILE>){
        chomp(\$line);
        @f=split(/\\t+/,\$line);
        next if(\$f[5] eq "." || \$f[4]>2);
        \$half_intron_size=(\$f[2]-\$f[1])/2;
        if(\$f[5] eq "+"){
          \$output{"don\\t\$f[0]\\t\$f[1]\\t\$f[5]"}=\$half_intron_size unless(defined(\$don{"\$f[0] \$f[1] \$f[5]"}));
          \$output{"acc\\t\$f[0]\\t\$f[2]\\t\$f[5]"}=\$half_intron_size unless(defined(\$acc{"\$f[0] \$f[2] \$f[5]"}));
          \$output{"pair\\t\$f[0]\\t\$f[1]\\t\$f[2]\\t\$f[5]"}=\$half_intron_size unless(defined(\$don{"\$f[0] \$f[1] \$f[5]"}) || defined(\$acc{"\$f[0] \$f[2] \$f[5]"}));
        }else{
          \$output{"acc\\t\$f[0]\\t\$f[1]\\t\$f[5]"}=\$half_intron_size unless(defined(\$acc{"\$f[0] \$f[1] \$f[5]"}));
          \$output{"don\\t\$f[0]\\t\$f[2]\\t\$f[5]"}=\$half_intron_size unless(defined(\$don{"\$f[0] \$f[2] \$f[5]"}));
          \$output{"pair\\t\$f[0]\\t\$f[2]\\t\$f[1]\\t\$f[5]"}=\$half_intron_size unless(defined(\$don{"\$f[0] \$f[2] \$f[5]"}) || defined(\$acc{"\$f[0] \$f[1] \$f[5]"}));
        }
      }
      foreach my \$k(sort keys %output){
        print "\$k\\t\$output{\$k}\\n";
      }
    }' ${merged_gtf_tlf} > markov_negative_introns.tsv
  """
}

process TRAIN_CNN_MODELS {
  publishDir "${params.outdir}/markov_training", mode: 'copy'
  label 'bigmem'
  input:
    path genome
    path positive_introns
    path negative_introns
    val  cnn_upstream_bases
    val  cnn_downstream_bases
    val  cnn_epochs
    val  cnn_batch_size
    val  cnn_learning_rate
    val  cnn_device
  output:
    path "cnn_models", emit: model_dir
    path "cnn_models/cnn_models.json", emit: model_manifest
  script:
  """
  mkdir -p cnn_models
  python3 ${projectDir}/scripts/train_cnn_v3_junction_models.py     --genome ${genome}     --positive-introns ${positive_introns}     --negative-introns ${negative_introns}     --output-dir cnn_models     --upstream ${cnn_upstream_bases}     --downstream ${cnn_downstream_bases}     --epochs ${cnn_epochs}     --batch-size ${cnn_batch_size}     --learning-rate ${cnn_learning_rate}     --device ${cnn_device}
  """
}

process BUILD_PWM_POSITIVE {
  label 'bigmem'
  input:
    path genome
    path positive_introns
    val  exon_bases
  output:
    path "coding.pwm", emit: coding_pwm
  script:
  """
  cat ${positive_introns} | perl ${params.eviann_src}/compute_junction_scores_bed.pl ${genome} ${exon_bases} 1>coding.pwm 2>coding.pwm.err
  """
}

process BUILD_PWM_NEGATIVE {
  label 'bigmem'
  input:
    path genome
    path negative_introns
    val  exon_bases
  output:
    path "neg.pwm", emit: neg_pwm
  script:
  """
  cat ${negative_introns} | perl ${params.eviann_src}/compute_junction_scores_bed.pl ${genome} ${exon_bases} 1>neg.pwm 2>neg.pwm.err
  """
}

process SCORE_TRANSCRIPTS {
  label 'bigmem'
  input:
    path transcripts_gff_formatted
    path genome
    path model_dir
    path model_manifest
  output:
    path "transcript_splice_scores.txt", emit: scores

  script:
  """
  python3 ${projectDir}/scripts/score_transcripts_with_cnn.py     --transcripts-gff ${transcripts_gff_formatted}     --genome ${genome}     --model-manifest ${model_manifest}     --output transcript_splice_scores.txt.tmp     --device ${params.cnn_device}     --batch-size ${params.cnn_batch_size}     2>transcript_splice_scores.err
  mv transcript_splice_scores.txt.tmp transcript_splice_scores.txt
  """
}
