/** The Markdown files of the repository that become pages, and where their links lead on the website. */
import { existsSync, globSync, readFileSync, statSync } from "node:fs";
import { basename, join, posix, resolve } from "node:path";
import { parse } from "yaml";

export const repo = "https://github.com/LionSR/physics";
export const base = "/physics/";
// Astro runs in site/.
export const root = resolve("..");
export const read = (file: string) => readFileSync(join(root, file), "utf8");

interface Publication {
  path: string;
  title: string;
  short_title: string;
}

interface Page {
  file: string;
  id: string;
  /** Markdown between the title and the text. */
  intro?: string;
  /** Markdown before the first section, after the summary. */
  overview?: string;
}

const publications = (kind: string): Publication[] =>
  globSync(`${kind}/*/AGENTS.md`, { cwd: root })
    .sort()
    .map((file) => ({ ...parse(read(file).split("---\n")[1]), path: posix.dirname(file) }));
export const papers = publications("papers");
export const reproductions = publications("reproductions");

export const pdfs = globSync("papers/*/paper/{main,supplement}.pdf", { cwd: root });

export const title = (file: string) => read(file).split("\n", 1)[0].replace(/^# /, "");

/** The table in the README of a comparison that sets its theories against the experiment. */
function theories({ path }: Publication) {
  const table = read(`${path}/README.md`).match(/^\|.*\n\|[-| :]+\n(\|.*\n)+/m);
  if (!table) throw new Error(`${path}/README.md has no table of the theories`);
  return `## Theories compared with the experiment\n\n${table[0]}`;
}

/** The main text of a publication and its supplementary texts, which link to each other. */
function pagesOf({ path, title: name }: Publication, main: string, overview?: string): Page[] {
  const folder = posix.relative(posix.dirname(main), "supplementary");
  const notes = globSync(`${path}/supplementary/*.md`, { cwd: root }).sort();
  const links = notes.map((file) => `[${title(file)}](${folder}/${basename(file)})`);
  return [
    {
      file: `${path}/${main}`,
      id: path,
      intro: [`[Code, data and citation](${repo}/tree/main/${path})`, ...links].join(" · "),
      overview,
    },
    ...notes.map((file) => ({
      file,
      id: `${path}/${basename(file, ".md")}`,
      intro: `Supplementary to [${name}](../${main}).`,
    })),
  ];
}

export const pages: Page[] = [
  { file: "README.md", id: "index" },
  { file: "reproductions/README.md", id: "reproductions" },
  ...reproductions.flatMap((p) => pagesOf(p, "paper/report.md", theories(p))),
  ...papers.flatMap((p) => pagesOf(p, "README.md")),
];

/** Address of a link in a file of the repository: a page, a PDF of this site, or a file on GitHub. */
export function address(link: string, from: string) {
  const blob = `${repo}/blob/main/`;
  const inRepo = link.startsWith(blob);
  if (!inRepo && /^(#|[a-z]+:)/.test(link)) return link;
  const [target, anchor] = link.split("#");
  const path = inRepo
    ? target.slice(blob.length)
    : posix.join(posix.dirname(from), target).replace(/\/$/, "");
  const hash = anchor ? `#${anchor}` : "";
  const page = pages.find((p) => p.file === path || p.id === path);
  if (page) return base + (page.id === "index" ? "" : `${page.id}/`) + hash;
  if (pdfs.includes(path)) return base + path + hash;
  // statSync throws for a missing file, and so a broken link stops the build.
  const kind = statSync(join(root, path)).isDirectory() ? "tree" : "blob";
  return `${repo}/${kind}/main/${path}${hash}`;
}

/** Address of a file that a text names in code font, by its path in the folder of the publication. */
export function mentioned(name: string, from: string) {
  const [kind, slug] = from.split("/");
  if (!name.includes("/") || !slug) return undefined;
  const path = posix.join(kind, slug, name);
  if (!existsSync(join(root, path))) return undefined;
  return address(posix.relative(posix.dirname(from), path), from);
}
