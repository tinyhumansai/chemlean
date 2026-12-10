import { CheckIcon, CopyIcon } from "lucide-react"

import { useCopy } from "@/lib/copy"
import { PYPI } from "@/lib/site"

const COMMAND = "uv tool install chemlean"

/** The command that installs Chemlean, ready to copy. */
export function Install() {
  const { status, copy } = useCopy(COMMAND)
  return (
    <div>
      <div className="hero-filled flex h-14 w-full max-w-[26rem] items-center rounded-lg pr-2 pl-5 font-mono text-[0.9375rem] sm:text-base">
        <code className="min-w-0 flex-1 overflow-x-auto whitespace-nowrap">
          <span
            aria-hidden
            className="mr-2 opacity-50 select-none max-sm:hidden"
          >
            $
          </span>
          {COMMAND}
        </code>
        <button
          onClick={copy}
          aria-label="Copy the install command"
          className="grid size-10 shrink-0 place-items-center rounded-md hover:bg-current/10 focus-visible:outline-2 focus-visible:outline-current"
        >
          {status === "copied" ? (
            <CheckIcon className="size-5" />
          ) : (
            <CopyIcon className="size-5" />
          )}
        </button>
      </div>
      <p className="mt-3">
        Or{" "}
        <code className="font-mono text-[0.9375em]">pip install chemlean</code>.{" "}
        <a
          href={PYPI}
          className="underline decoration-current/40 underline-offset-4 hover:decoration-current"
        >
          See it on PyPI
        </a>
      </p>
      <p aria-live="polite" className={status === "failed" ? "" : "sr-only"}>
        {status === "copied" && "Copied"}
        {status === "failed" && "Could not copy. Select the text instead."}
      </p>
    </div>
  )
}
