import { relative } from "node:path";
import { fileURLToPath } from "node:url";
import { satteri } from "@astrojs/markdown-satteri";
import starlight from "@astrojs/starlight";
import { defineConfig } from "astro/config";
import katex from "katex";
import {
  address,
  base,
  mentioned,
  papers,
  repo,
  reproductions,
  root,
} from "./src/publications.ts";

// The class keeps the spacing rules of Starlight out of the markup of KaTeX.
const tex = (value: string, displayMode: boolean) => {
  const tag = displayMode ? "div" : "span";
  const html = katex.renderToString(value, { displayMode });
  return { type: "html" as const, value: `<${tag} class="not-content">${html}</${tag}>` };
};
const source = (url: URL | undefined) => relative(root, fileURLToPath(url!));
const entries = (publications: typeof papers) =>
  publications.map((p) => ({ label: p.short_title, link: `/${p.path}/` }));

export default defineConfig({
  site: "https://sirui-lu.com",
  base,
  trailingSlash: "always",
  markdown: {
    processor: satteri({
      features: { math: true, smartPunctuation: false },
      mdastPlugins: [
        {
          name: "tex",
          inlineMath: (node) => tex(node.value, false),
          math: (node) => tex(node.value, true),
        },
        {
          name: "links",
          link(node, ctx) {
            ctx.setField(node, "url", address(node.url, source(ctx.fileURL)));
          },
          inlineCode(node, ctx) {
            const url = mentioned(node.value, source(ctx.fileURL));
            if (url && ctx.parent(node).type !== "link")
              ctx.wrapNode(node, { type: "link", url, children: [] });
          },
        },
      ],
    }),
  },
  integrations: [
    starlight({
      title: "Physics",
      description: "Papers in physics, and comparisons of theories with published experiments",
      social: [{ icon: "github", label: "GitHub", href: repo }],
      customCss: ["katex/dist/katex.min.css", "./src/styles.css"],
      expressiveCode: { defaultProps: { frame: "none" } },
      pagination: false,
      sidebar: [
        { label: "Overview", link: "/" },
        { label: "Papers", items: entries(papers) },
        {
          label: "Experiments",
          items: [
            ...entries(reproductions),
            { label: "Rules for comparisons", link: "/reproductions/" },
          ],
        },
      ],
    }),
  ],
});
