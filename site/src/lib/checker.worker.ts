/** Runs Chemlean itself in the browser, on Python compiled to WebAssembly. */

import driver from "./driver.py?raw"

type Python = {
  FS: {
    mkdirTree(path: string): void
    writeFile(path: string, text: string): void
  }
  runPython(code: string): unknown
  globals: { get(name: string): (source: string) => string }
}

const base = self.location.origin + import.meta.env.BASE_URL

async function start() {
  const address = `${base}pyodide/pyodide.mjs`
  const [{ loadPyodide }, files] = await Promise.all([
    import(/* @vite-ignore */ address) as Promise<{
      loadPyodide(options: { indexURL: string }): Promise<Python>
    }>,
    fetch(`${base}chemlean.json`).then((response) => {
      if (!response.ok) throw new Error("the checker could not be downloaded")
      return response.json() as Promise<Record<string, string>>
    }),
  ])
  const python = await loadPyodide({ indexURL: `${base}pyodide/` })
  for (const [path, source] of Object.entries(files)) {
    const file = `/chemlean/${path}`
    python.FS.mkdirTree(file.slice(0, file.lastIndexOf("/")))
    python.FS.writeFile(file, source)
  }
  // Where the program is, so that a record which it keeps has a folder to be in.
  python.FS.mkdirTree("/programs")
  python.runPython(driver)
  return python.globals.get("check_program")
}

const ready = start()

self.onmessage = async ({
  data,
}: MessageEvent<{ id: number; source: string }>) => {
  try {
    const check = await ready
    self.postMessage({ id: data.id, started: true })
    self.postMessage({ id: data.id, outcome: JSON.parse(check(data.source)) })
  } catch (error) {
    self.postMessage({ id: data.id, failure: String(error) })
  }
}
