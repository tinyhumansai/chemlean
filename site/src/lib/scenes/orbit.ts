/** Something thrown sideways above the Earth, pulled step by step by nothing but gravity. */

import { ball, type Drawing, stamp } from "@/lib/scenes/scene"

/** The speed in kilometres per second. */
export type Choice = number

// In thousands of kilometres and thousands of seconds. The same numbers as in `orbits`.
const PULL = 398.6004
const EARTH = 6.3781
const START = EARTH + 1
const STEP = 0.004

type Path = { points: [number, number][]; end: "ground" | "closed" | "gone" }

function follow(speed: number): Path {
  let [x, y] = [0, -START]
  let [u, v] = [speed, 0]
  const points: [number, number][] = [[x, y]]
  const pull = () => {
    const r = Math.hypot(x, y)
    return [(-PULL * x) / r ** 3, (-PULL * y) / r ** 3]
  }
  for (let i = 0; i < 100_000; i++) {
    // Half a push, a step, and half a push, which keeps the orbit from drifting.
    let [a, b] = pull()
    u += (a * STEP) / 2
    v += (b * STEP) / 2
    const left = x < 0
    x += u * STEP
    y += v * STEP
    ;[a, b] = pull()
    u += (a * STEP) / 2
    v += (b * STEP) / 2
    if (i % 4 === 0) points.push([x, y])
    const far = Math.hypot(x, y)
    if (far < EARTH) return { points, end: "ground" }
    if (far > 160) return { points, end: "gone" }
    if (left && x >= 0 && y < 0) return { points, end: "closed" }
  }
  return { points, end: "closed" }
}

export function orbit(): Drawing<Choice> {
  const earth = ball(["#d8f3ff", "#3f86c9", "#0c1c4d"])
  const stars = Array.from({ length: 90 }, () => [
    Math.random(),
    Math.random(),
    0.4 + Math.random() * 1.1,
  ])
  let path: Path | undefined
  let chosen = 0
  let time = 0
  let zoom = 0
  let middle = 0

  return {
    set(speed) {
      if (speed === chosen) return
      chosen = speed
      path = follow(speed)
      time = 0
    },
    draw({ pen, width, height, passed, ink, still }) {
      if (!path) return
      const { points, end } = path
      // Closed orbits are shown whole. One that never closes runs out of the picture.
      const deep =
        end === "closed" ? Math.max(...points.map(([, y]) => y)) : EARTH * 1.6
      const wide =
        end === "closed"
          ? Math.max(...points.map(([x]) => Math.abs(x)))
          : EARTH * 1.6
      // Lie the orbit on its side, so that a long one has room.
      const wantedZoom = Math.min(
        (width * 0.84) / (deep + START),
        (height * 0.84) / (wide * 2)
      )
      const wantedMiddle = (deep - START) / 2
      const ease = still || !zoom ? 1 : 1 - Math.exp(-passed * 3.5)
      zoom += (wantedZoom - zoom) * ease
      middle += (wantedMiddle - middle) * ease
      const place = ([x, y]: [number, number]): [number, number] => [
        width / 2 + (y - middle) * zoom,
        height / 2 - x * zoom,
      ]

      pen.fillStyle = ink
      for (const [x, y, size] of stars) {
        pen.globalAlpha = 0.28 * size
        pen.fillRect(x * width, y * height, size * 1.6, size * 1.6)
      }
      pen.globalAlpha = 1

      time += passed
      // Every path takes a few seconds to draw, however long it takes in space.
      const lasts = end === "ground" ? 2.6 : 5
      const pause = end === "closed" ? 0 : 1.4
      const round = Math.floor(time / (lasts + pause))
      const within = time % (lasts + pause)
      const share = still ? 1 : Math.min(1, within / lasts)
      const last = Math.floor(share * (points.length - 1))
      const whole = end === "closed" && (round > 0 || still)

      const trace = (from: number, to: number) => {
        pen.beginPath()
        for (let i = from; i <= to; i++) pen.lineTo(...place(points[i]))
        pen.stroke()
      }
      pen.strokeStyle = ink
      pen.lineWidth = 1.5
      pen.globalAlpha = 0.4
      trace(0, whole ? points.length - 1 : last)
      pen.globalAlpha = 1

      stamp(pen, earth, ...place([0, 0]), EARTH * zoom)

      pen.lineWidth = 3
      pen.lineCap = "round"
      trace(Math.max(0, last - Math.ceil(points.length * 0.07)), last)
      const [x, y] = place(points[last])
      if (end === "ground" && share === 1) {
        const grown = still ? 0.4 : (within - lasts) / pause
        pen.strokeStyle = "#ffb27a"
        pen.globalAlpha = 1 - grown
        pen.beginPath()
        pen.arc(x, y, 6 + grown * 46, 0, Math.PI * 2)
        pen.stroke()
        pen.globalAlpha = 1
      } else {
        pen.fillStyle = ink
        pen.beginPath()
        pen.arc(x, y, 5.5, 0, Math.PI * 2)
        pen.fill()
      }
    },
  }
}
