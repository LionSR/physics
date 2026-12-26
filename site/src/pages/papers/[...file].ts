import { readFileSync } from "node:fs";
import { join } from "node:path";
import type { APIRoute } from "astro";
import { pdfs, root } from "../../publications.ts";

export const getStaticPaths = () =>
  pdfs.map((file) => ({ params: { file: file.replace("papers/", "") }, props: { file } }));

export const GET: APIRoute = ({ props }) => new Response(readFileSync(join(root, props.file)));
