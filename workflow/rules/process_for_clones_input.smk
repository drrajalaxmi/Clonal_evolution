rule process_pyclone_input:
  input:
    variant = "results/{patient}/variant/pileup_all_mut.tsv",
    cnv = "results/{patient}/cnv/cnv_counts_all_sample.tsv",
    tumor_content = f"""{config["data"]["tumor_content"]}"""
  output:
    pyclone = "results/{patient}/pyclone_vi/pyclone_vi_input.tsv",
  params:
    output_dir ="results/{patient}/pyclone_vi"
  log:
    "logs/{patient}/pyclone_input_process.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/r_clone.yml"
  script:
    "/projects/sd948/Raji/helix/scripts/pyclone_vi_input_counts.R"



