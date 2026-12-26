# Website

The website <https://sirui-lu.com/physics/> shows the Markdown files of this repository. No page has a text of its own:

| Page | File |
|---|---|
| Overview | `README.md` |
| Rules for comparisons | `reproductions/README.md` |
| A comparison with an experiment | `reproductions/<slug>/paper/report.md`, with the table of the theories from the `README.md` of the folder after the summary |
| A paper | `papers/<slug>/README.md`, with links to its PDF files |
| Supplementary texts | `supplementary/*.md` of each folder |

A new folder gets its page without any change here. The sidebar shows the `short_title` in the frontmatter of its `AGENTS.md`. `src/publications.ts` finds the files and decides where their links lead: to a page, to a PDF that the site serves, or to the file on GitHub. File names in code font, such as `data/README.md`, become links as well. The build stops at a relative link to a file that does not exist and at a formula that KaTeX cannot read.

```sh
cd site
npm ci
npm run dev     # preview while writing; restart it after a change to a Markdown file
npm run check
npm run build
```

`.github/workflows/site.yml` builds the site for every pull request and publishes it from `main`.
