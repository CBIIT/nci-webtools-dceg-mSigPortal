// Drops copies of samples repeated under an aggregate "ALL" cancer; see database/README.md.
// Must run before the materialized views are refreshed.
const tables = [
  { table: "seqmatrix", keys: ["study", "strategy", "sample"] },
  { table: "exposure", keys: ["study", "strategy", "sample"] },
  { table: "association", keys: ["study", "strategy", "sample"] },
  { table: "etiology", keys: ["study", "strategy", "sample"] },
  { table: "pattern", keys: ["study", "sample"] },
];

export function getRemoveAggregateCancerRowsSql(table, keys) {
  const quoted = keys.map((key) => `"${key}"`);
  const groupKeys = quoted.filter((key) => key !== '"sample"');
  const join = (left, right) =>
    keys.map((key) => `${left}."${key}" = ${right}."${key}"`).join(" and ");
  return `
    with "aggregate" as (
      select distinct ${groupKeys.join(", ")} from "${table}" where "cancer" = 'ALL'
    ),
    "specific" as (
      select distinct ${quoted.map((key) => `t.${key}`).join(", ")}
      from "${table}" t
      join "aggregate" a using (${groupKeys.join(", ")})
      where t."cancer" <> 'ALL'
    )
    delete from "${table}" t
    using "specific" s
    where t."cancer" = 'ALL' and ${join("t", "s")}`;
}

export const removeAggregateCancerRows = {
  description: 'Remove samples duplicated under an aggregate "ALL" cancer',
  type: "postImport",
  callback: async (connection, logger) => {
    for (const { table, keys } of tables) {
      const start = Date.now();
      try {
        const { rowCount } = await connection.query(
          getRemoveAggregateCancerRowsSql(table, keys),
        );
        const duration = ((Date.now() - start) / 1000).toFixed(2);
        logger.info(
          `Removed ${rowCount} aggregate "ALL" cancer rows from "${table}" in ${duration}s`,
        );
      } catch (error) {
        const duration = ((Date.now() - start) / 1000).toFixed(2);
        logger.error(
          `Failed to remove aggregate "ALL" cancer rows from "${table}" after ${duration}s: ${error.message}`,
        );
        throw error;
      }
    }
  },
};
