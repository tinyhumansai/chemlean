import { to } from "@/lib/site"

export default function NotFound() {
  return (
    <div className="mx-auto w-full max-w-2xl px-5 py-24 text-lg leading-relaxed">
      <h1 className="text-4xl font-bold tracking-tight">
        There is no page here
      </h1>
      <p className="mt-4">
        Search for it above, or start from the{" "}
        <a className="link" href={to("/library/")}>
          library
        </a>{" "}
        or the{" "}
        <a className="link" href={to("/reference/")}>
          language reference
        </a>
        .
      </p>
    </div>
  )
}
