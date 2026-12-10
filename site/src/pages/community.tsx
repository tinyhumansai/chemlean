import { Docs } from "@/components/docs"
import { Button } from "@/components/ui/button"
import { DISCORD, GITHUB, to } from "@/lib/site"

export default function Community({ path }: { path: string }) {
  const link = (title: string, href: string) => (
    <a className="link" href={href}>
      {title}
    </a>
  )
  return (
    <Docs path={path} title="Get involved">
      <div className="prose">
        <p>
          Chemlean is young and its library has gaps. Chemists, physicists,
          teachers, and programmers are all needed, and you do not have to be
          all four.
        </p>
        <h2 id="talk-to-us">Talk to us</h2>
        <p>
          We are on the TinyHumans Discord. Ask for help with a program, show
          what you made, or say which part of the world you want to see written
          down.
        </p>
        <p>
          <Button asChild className="h-10 px-4 text-base">
            <a href={DISCORD}>Join the Discord</a>
          </Button>
        </p>
        <h2 id="report-a-mistake">Report a mistake</h2>
        <p>
          If the checker accepts something false, we want to know before anyone
          else relies on it. {link("Open an issue", `${GITHUB}/issues/new`)}{" "}
          with a short program, what you expected, and what happened. The
          playground gives you a link to any program.
        </p>
        <h2 id="add-something">Add something</h2>
        <ul>
          <li>
            <strong>A law or an experiment.</strong> The{" "}
            {link(
              "library lists what is missing",
              to("/library/#what-is-still-missing")
            )}
            . A part goes on the map first, and then it is written.
          </li>
          <li>
            <strong>A better explanation.</strong> Every page here ends with a
            link to its text on GitHub.
          </li>
          <li>
            <strong>The language itself.</strong> Read the{" "}
            {link("decisions", to("/decisions/"))} made so far and the{" "}
            {link("roadmap", to("/roadmap/"))}, then start a conversation.
          </li>
        </ul>
        <p>
          The {link("contributing guide", to("/contributing/"))} has the checks
          to run, and the{" "}
          {link("code of conduct", `${GITHUB}/blob/main/CODE_OF_CONDUCT.md`)}{" "}
          applies everywhere.
        </p>
      </div>
    </Docs>
  )
}
