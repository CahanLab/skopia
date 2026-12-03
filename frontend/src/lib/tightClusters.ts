/** What a tight-clusters run reports back (the adaptor's summary). */
export interface TightClustersCurvePoint {
  threshold: number
  n_tight_clusters: number
  fraction: number
}

export interface TightClustersResult {
  key_added: string
  score_column: string
  graph_key: string | null
  n_tight_clusters: number
  n_cells: number
  n_assigned: number
  fraction_assigned: number
  curve: TightClustersCurvePoint[]
  clusters_per_partition: number[]
  note?: string
}

const pct = (f: number) => `${(f * 100).toFixed(f < 0.1 ? 1 : 0)}%`

/** The run in a sentence, then what the other thresholds would have given:
 * the stability threshold is the dial most worth a second run, and the curve
 * is already computed. */
export function tightClustersMessage(r: TightClustersResult): string {
  const lo = Math.min(...r.clusters_per_partition)
  const hi = Math.max(...r.clusters_per_partition)
  const partitions = lo === hi ? `${lo} clusters each` : `${lo} to ${hi} clusters`
  const head =
    `${r.n_tight_clusters} ${r.n_tight_clusters === 1 ? 'tight cluster' : 'tight clusters'} holding ${r.n_assigned.toLocaleString()} of ` +
    `${r.n_cells.toLocaleString()} cells (${pct(r.fraction_assigned)}) → .obs["${r.key_added}"]; ` +
    `stability in .obs["${r.score_column}"]. The ${r.clusters_per_partition.length} Leiden partitions had ${partitions}.`
  const others = r.curve
    .map((c) => `${c.threshold}: ${c.n_tight_clusters} (${pct(c.fraction)})`)
    .join(', ')
  return `${head}${r.note ? ` ${r.note}` : ''} Tight clusters (cells kept) by threshold: ${others}.`
}
