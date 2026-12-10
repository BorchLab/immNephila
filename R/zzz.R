# Suppress R CMD check NOTEs about data.table syntax
utils::globalVariables(c("distance", "..cols", ".",
                         "clono_from", "clono_to",
                         "v_gene", "distance_alpha", "distance_beta",
                         "weight_alpha", "weight_beta",
                         # diagnostics-sharing.R
                         "count", "clone", "donor", "stratum", "max_count",
                         "K", "D_s", "n_js", "p_js", "need", "avail", "m",
                         # diagnostics-controls.R
                         "N", "cl", "lab", "top", "auroc",
                         # 0.99.4: data.table NSE in build_network.R
                         # (the endpoint coercion), summarize.R
                         # (.block_component_fraction) and transport.R
                         # (the reference graph's provenance stamp)
                         "from", "to", "size", "samples"))
