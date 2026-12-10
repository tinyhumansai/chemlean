import repository from "virtual:repository"

import { Docs } from "@/components/docs"
import { to } from "@/lib/site"

export default function Decisions({ path }: { path: string }) {
  const records = repository.documents.filter(({ file }) =>
    file.startsWith("docs/adr/")
  )
  return (
    <Docs path={path} title="Decisions">
      <p className="text-lg leading-relaxed">
        Choices that are hard to reverse, each with what was known at the time
        and what else was considered. A record is never edited. A later one
        replaces it.
      </p>
      <ul className="mt-8">
        {records.map(({ path, title }) => (
          <li key={path} className="border-t py-3">
            <a className="link" href={to(path)}>
              {title.replace(/^\d+\. /, "")}
            </a>
          </li>
        ))}
      </ul>
    </Docs>
  )
}
