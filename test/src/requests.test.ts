import { awaitStableState, tplTest } from "@platforma-sdk/test";
import { deepStrictEqual } from "node:assert";
import { resolve } from "node:path";

// Build the workflow first. Rendering a plan requires a backend, but runs no jobs.
tplTest.skipIf(!process.env.PL_ADDRESS)(
  "Wilcoxon keeps four CPUs and doubles both RAM requests",
  async ({ helper }) => {
    const result = await helper.renderTemplate(
      false,
      {
        type: "from-file",
        path: resolve(
          import.meta.dirname,
          "../../workflow/dist/tengo/tpl/test.requests.test.plj.gz",
        ),
      },
      ["attempts"],
      () => ({}),
    );
    const attempts = await awaitStableState(
      result.computeOutput("attempts", (a) => a?.getDataAsJson()),
      30000,
    );
    const GiB = 2 ** 30;
    deepStrictEqual(attempts, [
      { cpu: 4, small: 32 * GiB, large: 126 * GiB },
      { cpu: 4, small: 64 * GiB, large: 252 * GiB },
      { cpu: 4, small: 128 * GiB, large: 504 * GiB },
    ]);
  },
);
