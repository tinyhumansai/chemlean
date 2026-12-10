/** Writes every page of the built site as its own HTML file, and a list of them all. */

import { mkdirSync, readFileSync, rmSync, writeFileSync } from "node:fs"
import { dirname, resolve } from "node:path"

const root = resolve(import.meta.dirname, "..")
const dist = resolve(root, "dist")
const site = "https://tinyhumansai.github.io/chemlean"

const { pages } = await import(resolve(root, "dist-ssr/entry-server.js"))
const template = readFileSync(resolve(dist, "index.html"), "utf8")

const escape = (text) =>
  text
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll('"', "&quot;")

/** Replace text that must be there exactly once. */
function fill(html, from, to) {
  if (html.split(from).length !== 2)
    throw new Error(`index.html must hold '${from}' once`)
  return html.replace(from, () => to)
}

for (const { path, title, about, render } of pages) {
  let html = fill(template, "%TITLE%", escape(title))
  html = fill(html, "%ABOUT%", escape(about))
  html = fill(
    html,
    '<div id="root"></div>',
    `<div id="root">${await render()}</div>`
  )
  const file = resolve(
    dist,
    `.${path.endsWith("/") ? `${path}index.html` : path}`
  )
  mkdirSync(dirname(file), { recursive: true })
  writeFileSync(file, html)
}

const listed = pages.filter(({ path }) => path.endsWith("/"))
writeFileSync(
  resolve(dist, "sitemap.txt"),
  listed.map(({ path }) => `${site}${path}\n`).join("")
)
rmSync(resolve(root, "dist-ssr"), { recursive: true })
console.log(`wrote ${pages.length} pages`)
