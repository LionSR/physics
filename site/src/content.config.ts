import { relative, join } from "node:path";
import { pathToFileURL } from "node:url";
import { docsSchema } from "@astrojs/starlight/schema";
import type { Loader } from "astro/loaders";
import { defineCollection } from "astro:content";
import { pages, read, root, title } from "./publications.ts";

/** Reads the pages from the repository. The first line of every file is its title. */
const repository: Loader = {
  name: "repository",
  async load({ store, parseData, renderMarkdown, generateDigest }) {
    store.clear();
    for (const { file, id, intro = "", overview } of pages) {
      const path = join(root, file);
      const [, ...lines] = read(file).split("\n");
      if (overview) {
        const first = lines.findIndex((line) => line.startsWith("## "));
        if (first < 0) throw new Error(`${file} has no section`);
        lines.splice(first, 0, overview);
      }
      const body = `${intro}\n\n${lines.join("\n")}`;
      const rendered = await renderMarkdown(body, { fileURL: pathToFileURL(path) });
      const data = await parseData({ id, data: { title: title(file) } });
      store.set({
        id,
        data,
        body,
        rendered,
        filePath: relative(".", path),
        digest: generateDigest(body),
        assetImports: rendered.metadata?.imagePaths,
      });
    }
  },
};

export const collections = {
  docs: defineCollection({ loader: repository, schema: docsSchema() }),
};
