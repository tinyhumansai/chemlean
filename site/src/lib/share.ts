/** Programs in links. The text travels after `#`, so it is never sent to a server. */

export function encode(source: string): string {
  const bytes = new TextEncoder().encode(source)
  const text = Array.from(bytes, (byte) => String.fromCharCode(byte)).join("")
  return btoa(text).replaceAll("+", "-").replaceAll("/", "_").replace(/=+$/, "")
}

export function decode(code: string): string | undefined {
  try {
    const text = atob(code.replaceAll("-", "+").replaceAll("_", "/"))
    const bytes = Uint8Array.from(text, (c) => c.charCodeAt(0))
    return new TextDecoder("utf-8", { fatal: true }).decode(bytes)
  } catch {
    return undefined
  }
}
