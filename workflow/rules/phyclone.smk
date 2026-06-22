rule run_phyclone_run:
  input: 
    cluster = "results/{patient}/pyclone_vi/{patient}_pyclone_vi.tsv" , 
    tsv = "results/{patient}/pyclone_vi/pyclone_vi_input.tsv" 
  output:
    "results/{patient}/pyclone_vi/{patient}_phyclone.h5"
  log: 
    "logs/{patient}/run_phyclone_run.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  params:
    #n_iters = f"""{config["pyclone_vi"]["n_iters"]}""",
    particle = f"""{config["phyclone"]["num-particles"]}""",       
    #trace_dir = "results/pyclone/trace/{patient}/",
    seed = f"""{config["phyclone"]["seed"]}""",
    chains = f"""{config["phyclone"]["num-chains"]}"""
  shell:
    """
      phyclone run \
            -i {input.tsv} \
            -c {input.cluster} \
            -o {output} \
            --seed {params.seed} \
            --num-particles {params.particle} \
            --num-chains {params.chains}

    """

rule run_phyclone_map:
  input:
    run = "results/{patient}/pyclone_vi/{patient}_phyclone.h5"
  output:
    table = "results/{patient}/pyclone_vi/{patient}_phyclone_table.tsv",
    tree = "results/{patient}/pyclone_vi/{patient}_phyclone_tree.nwk" 
    #prevalence = "results/{patient}/pyclone_vi/{patient}_phyclone_prevalence.tsv"
  log:
    "logs/{patient}/run_phyclone_map.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """
      phyclone map \
            -i {input.run} \
            -t {output.tree} \
            -o {output.table}
    """


rule run_phyclone_consensus:
  input:
    run = "results/{patient}/pyclone_vi/{patient}_phyclone.h5"
  output:
    table = "results/{patient}/pyclone_vi/{patient}_phyclone_consensus_table.tsv",
    tree = "results/{patient}/pyclone_vi/{patient}_phyclone_consensus_tree.nwk"
    #prevalence = "results/{patient}/pyclone_vi/{patient}_phyclone_prevalence.tsv"
  log:
    "logs/{patient}/run_phyclone_map.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """
      phyclone consensus \
            -i {input.run} \
            -t {output.tree} \
            -o {output.table}
    """


rule plot_phyclone_tree:
  input:
    newick="results/{patient}/pyclone_vi/{patient}_phyclone_consensus_tree.nwk",
    results_table="results/{patient}/pyclone_vi/{patient}_phyclone_consensus_table.tsv"
  output:
    tree_plot="results/{patient}/pyclone_vi/{patient}_phyclone_consensus_tree_plot.png"
  log:
    "logs/{patient}/run_phyclone_map.log"        
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  script:
    """/projectsp/sd948/Raji/helix/scripts/plot_phyclone_tree.py"""
