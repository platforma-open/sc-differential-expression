import { ML, awaitStableState, tplTest } from "@platforma-sdk/test";
import { deepStrictEqual } from "node:assert";

const axesSpec = [{ name: "test/id", type: "String", annotations: { "pl7.app/label": "ID" } }];
const spec = (name: string, valueType: string) => ({
  kind: "PColumn",
  name,
  valueType,
  axesSpec,
  annotations: { "pl7.app/label": name },
});

tplTest.skipIf(!process.env.PL_ADDRESS)(
  "conversion preserves full join, labels and Parquet output",
  { timeout: 360000 },
  async ({ helper, driverKit }) => {
    const result = await helper.renderTemplate(
      false,
      { type: "from-file", path: "../workflow/dist/tengo/tpl/test.conversion.test.plj.gz" },
      ["csv", "oldCsv", "parquet", "oldParquet"],
      (tx) => {
        const column = (data: Record<string, number | string>) => {
          const ref = tx.createStruct(
            { name: "PColumnData/Json", version: "1" },
            JSON.stringify({ keyLength: 1, data }),
          );
          tx.lockInputs(ref);
          return ref;
        };
        const specs = { a: spec("counts", "Int"), b: spec("group", "String") };
        return {
          specs: tx.createValue(ML.Pl.JsonObject, JSON.stringify(specs)),
          a: column({ '["01"]': 1, '["02"]': 2 }),
          b: column({ '["02"]': "x", '["03"]': "y" }),
        };
      },
    );
    const content = async (output: "csv" | "oldCsv" | "parquet" | "oldParquet") => {
      const handle = await awaitStableState(
        result.computeOutput(output, (acc, ctx) =>
          acc ? driverKit.blobDriver.getOnDemandBlob(acc.persist(), ctx).handle : undefined,
        ),
        300000,
      );
      return driverKit.blobDriver.getContent(handle!);
    };
    deepStrictEqual(await content("csv"), await content("oldCsv"));
    deepStrictEqual(await content("parquet"), await content("oldParquet"));
  },
);
