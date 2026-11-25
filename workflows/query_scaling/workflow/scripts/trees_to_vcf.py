import sys

import tskit

ts = tskit.load(sys.argv[1])
tables = ts.dump_tables()
tables.individuals.clear()
tables.nodes.individual = [-1] * tables.nodes.num_rows
ts = tables.tree_sequence()
ts.write_vcf(sys.stdout, ploidy=2, contig_id=sys.argv[2])
