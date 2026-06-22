rule run_pyclone_vi_fit:
  input: 
    tsv = "results/{patient}/pyclone_vi/pyclone_vi_input.tsv" 
  output:
    "results/{patient}/pyclone_vi/{patient}.h5"
  log: 
    "logs/{patient}/run_pyclone_vi.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  params:
     #n_iters = f"""{config["pyclone_vi"]["n_iters"]}""",
     density = f"""{config["pyclone_vi"]["density"]}""",       
     #trace_dir = "results/pyclone/trace/{patient}/",
     restarts = f"""{config["pyclone_vi"]["num-restarts"]}""",
     weight = f"""{config["pyclone_vi"]["mix-weight-prior"]}""",
     seed = f"""{config["pyclone_vi"]["seed"]}""",
     cluster = f"""{config["pyclone_vi"]["num-clusters"]}""",         
  shell:
    """
      mkdir -p results/{wildcards.patient}/pyclone_vi/
      pyclone-vi fit \
            --in-file {input.tsv} \
            --out-file {output} \
            --num-clusters {params.cluster} \
            --num-restarts {params.restarts} \
	    --mix-weight-prior {params.weight} \
            --density {params.density}
    """


rule run_pyclone_vi_write:
  input:
    pyclone_fit = "results/{patient}/pyclone_vi/{patient}.h5"
  output:
    "results/{patient}/pyclone_vi/{patient}_pyclone_vi.tsv"
  log:
    "logs/{patient}/run_pyclone_vi_write.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """
      pyclone-vi write-results-file \
            --in-file {input.pyclone_fit} \
            --out-file {output} 
    """
