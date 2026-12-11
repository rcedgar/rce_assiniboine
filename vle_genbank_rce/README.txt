(Resource) Expanded GenBank VLE dataset 16,837 -> 39,786

s3://assiniboine/rce/vle_genbank_rce.tz

Search by TaxID, exclude sequences length < 100 or > 10k

Total accessions
  39786 genbank_rce_all.accs      # total records from NCBI Nucleotide and Protein in vle_genbank_rce
  16837 assiniboine_vle_controls_gb260921.accs  # 16k VLE in previous gb260921 controls
  22949 rce_not_control.accs      # found 23k accessions not in gb260921 controls
  33949 rce_not_viroid_org.accs   # found 34k accessions not in viroid.org
   5837 viroid_org_genbank.accs   # 6k accessions from viroid.org
      0 control_not_rce.accs      # found all gb260921 controls
      0 viroid_org_not_rce.accs   # found everything in viroid.org database
      0 rce_not_Virus.accs        # nothing new by searching NCBI Virus database

FASTA files in vle_genbank_rce/big_gb_records/
Before and after clustering at 90% id

 Seqs  FASTA
29089  all_Nucleotide.fna      
 4153  all_Nucleotide.pctid90.fna      
10534  all_Protein.faa      # Protein_*.faa + ProteinShort_*.faa (1-99 aa)
 3725  all_Protein.pctid90.faa      # bash/vle_genbank_rce_all_protein.bash

 Short    TaxID                        Name
  ambi  3151679                Ambiviricota
  ambi  3479681   unclassified Ambiviricota
 avsun   185752               Avsunviroidae
 avsun  2788765  unclassified Avsunviroidae
 pospi   185751               Pospiviroidae
 pospi  1278204  unclassified Pospiviroidae
 pospi   574038    unclassified Pospiviroid
ribozy  2842242                 Ribozyviria
  mito  2732892                 Mitoviridae
uncvir   265963        unclassified viroids
uncsat    12877     unclassified satellites
csssat   141863       circ ssRNA satellites

In FASTA defline, short name is prepended to GenBank accession, e.g.

>avsun_KF867736.1 Peach latent mosaic viroid clone 1372_8_322 clone-lib P7, complete sequence.
>pospi_PZ786038.1 Potato spindle tuber viroid isolate Z8723 KATRU 2024, complete sequence.
