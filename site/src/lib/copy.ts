import { useState } from "react"

/**
 * Put text on the clipboard. Browsers offer `navigator.clipboard` only over HTTPS and on
 * localhost, so a preview on another address needs the older way: copying a selection.
 */
export async function copyText(text: string) {
  if (window.isSecureContext) return navigator.clipboard.writeText(text)
  const focused = document.activeElement
  const field = document.createElement("textarea")
  field.value = text
  field.readOnly = true
  field.style.cssText = "position:fixed;top:0;opacity:0"
  document.body.append(field)
  field.select()
  const copied = document.execCommand("copy")
  field.remove()
  if (focused instanceof HTMLElement) focused.focus()
  if (!copied) throw new Error("the browser did not copy the text")
}

/** Copies text, and says for a moment how that went. */
export function useCopy(text: string) {
  const [status, setStatus] = useState<"ready" | "copied" | "failed">("ready")

  async function copy() {
    try {
      await copyText(text)
      setStatus("copied")
    } catch {
      setStatus("failed")
    }
    setTimeout(() => setStatus("ready"), 2500)
  }

  return { status, copy }
}
