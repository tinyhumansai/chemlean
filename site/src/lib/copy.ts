import { useState } from "react"

/** Copies text, and says for a moment how that went. */
export function useCopy(text: string) {
  const [status, setStatus] = useState<"ready" | "copied" | "failed">("ready")

  async function copy() {
    try {
      await navigator.clipboard.writeText(text)
      setStatus("copied")
    } catch {
      setStatus("failed")
    }
    setTimeout(() => setStatus("ready"), 2500)
  }

  return { status, copy }
}
