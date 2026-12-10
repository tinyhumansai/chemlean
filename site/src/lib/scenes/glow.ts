/**
 * An electron in hydrogen that falls from one level to a lower one, and the light it gives off.
 *
 * Each dot is a place where the electron could be found. They are drawn at random from the wave
 * function that solves the Schrodinger equation, so they are dense where it is likely to be.
 */

import {
  ball,
  type Drawing,
  rotate,
  stamp,
  type Vector,
} from "@/lib/scenes/scene"

export type Choice = { upper: number; lower: number; nanometres: number }

const DOTS = 4200
const WAIT = 1.6
const FALL = 1.1
const ROUND = 5.5

/** The chance of each distance from the nucleus, in Bohr radii, for level n with momentum l. */
function radial(n: number, l: number, r: number): number {
  const x = (2 * r) / n
  // Laguerre polynomials, each from the two before it.
  const alpha = 2 * l + 1
  let previous = 0
  let value = 1
  for (let k = 0; k < n - l - 1; k++)
    [previous, value] = [
      value,
      ((2 * k + 1 + alpha - x) * value - (k + alpha) * previous) / (k + 1),
    ]
  return (r * x ** l * Math.exp(-x / 2) * value) ** 2
}

/** Places for the electron, in the state with no turn about the axis (m = 0). */
function cloud(n: number, l: 0 | 1): Vector[] {
  const far = n * (n + 4) * 2
  const steps = 1500
  const sums = [0]
  for (let i = 1; i <= steps; i++)
    sums.push(sums[i - 1] + radial(n, l, (i / steps) * far))
  return Array.from({ length: DOTS }, () => {
    const goal = Math.random() * sums[steps]
    let low = 0
    let high = steps
    while (high - low > 1) {
      const middle = (low + high) >> 1
      if (sums[middle] < goal) low = middle
      else high = middle
    }
    // Levels grow as n squared, so pull them in to see small ones and large ones together.
    const r = (((low + Math.random()) / steps) * far) ** 0.62
    const u = Math.random() * 2 - 1
    const up = l === 0 ? u : Math.cbrt(u)
    const turn = Math.random() * Math.PI * 2
    const flat = Math.sqrt(1 - up * up)
    return [r * flat * Math.cos(turn), r * up, r * flat * Math.sin(turn)]
  })
}

/** Roughly how light of one wavelength looks, or nothing if eyes cannot see it. */
export function colorOf(nanometres: number): string | undefined {
  if (nanometres < 380 || nanometres > 750) return undefined
  if (nanometres < 420) return "#9a4dff"
  if (nanometres < 450) return "#6a5cff"
  if (nanometres < 500) return "#28c3f0"
  if (nanometres < 570) return "#3fdc6a"
  if (nanometres < 620) return "#ffb03a"
  return "#ff3344"
}

export function nameOf(nanometres: number): string {
  if (nanometres < 380) return "ultraviolet"
  if (nanometres < 450) return "violet"
  if (nanometres < 500) return "blue-green"
  if (nanometres < 570) return "green"
  if (nanometres < 620) return "orange"
  return nanometres <= 750 ? "red" : "infrared"
}

const smooth = (x: number) => {
  const s = Math.max(0, Math.min(1, x))
  return s * s * (3 - 2 * s)
}

export function glow(): Drawing<Choice> {
  const nucleus = ball(["#ffb3ab", "#e5484d", "#7d1230"])
  let choice: Choice
  let levels = ""
  let high: Vector[] = []
  let low: Vector[] = []
  let time = 0
  let turned = 0

  return {
    set(next) {
      choice = next
      const asked = `${next.upper} ${next.lower}`
      if (asked === levels) return
      levels = asked
      high = cloud(next.upper, 1)
      low = cloud(next.lower, 0)
      time = 0
    },
    draw({ pen, width, height, passed, pointer, ink, still }) {
      time += passed
      turned += passed * 0.22
      const at = still ? WAIT + FALL * 0.9 : time % ROUND
      const fallen = still ? 1 : smooth((at - WAIT) / FALL)
      const back = still ? 0 : smooth((at - ROUND + 0.7) / 0.7)
      const share = fallen * (1 - back)
      const x0 = width * 0.44
      const y0 = height / 2
      const reach = (2 * choice.upper ** 2) ** 0.62 * 1.45
      const scale = (Math.min(width * 0.88, height) * 0.46) / reach
      const lean = pointer ? (pointer[1] / height - 0.5) * 0.9 : 0
      const side = pointer ? (pointer[0] / width - 0.5) * 1.2 : 0
      const turn: Vector = [0.35 + lean, turned + side, 0.32]

      // The light leaves as a short train of waves, in its own colour.
      const color = colorOf(choice.nanometres)
      const gone = still ? 0.55 : (at - WAIT - FALL * 0.35) / 2.1
      if (gone > 0 && gone < 1.15) {
        const middle = x0 + gone * (width - x0 + 160)
        // Waves drawn longer where they are longer, though not to scale.
        const long = 13 * Math.log2(choice.nanometres / 40)
        pen.save()
        pen.lineWidth = 3
        pen.lineCap = "round"
        pen.strokeStyle = color ?? ink
        if (color) {
          pen.shadowColor = color
          pen.shadowBlur = 22
        } else pen.setLineDash([1, 7])
        pen.beginPath()
        for (let d = -120; d <= 120; d += 2) {
          const size = 24 * Math.exp(-((d / 58) ** 2))
          pen.lineTo(
            middle + d,
            y0 + size * Math.sin(((d - time * 90) / long) * Math.PI * 2)
          )
        }
        pen.stroke()
        pen.restore()
      }

      pen.fillStyle = ink
      for (let i = 0; i < DOTS; i++) {
        // Dots fall one after another rather than all at once.
        const own = smooth(share * 1.6 - ((i % 97) / 97) * 0.6)
        const a = high[i]
        const b = low[i]
        const [x, y, z] = rotate(
          [
            a[0] + (b[0] - a[0]) * own,
            a[1] + (b[1] - a[1]) * own,
            a[2] + (b[2] - a[2]) * own,
          ],
          turn
        )
        const near = Math.max(0, Math.min(1, 0.5 + z / reach / 2))
        pen.globalAlpha = 0.16 + 0.62 * near
        const size = 1 + near * 1.1
        pen.fillRect(x0 + x * scale, y0 + y * scale, size, size)
      }
      pen.globalAlpha = 1
      stamp(pen, nucleus, x0, y0, 6)
    },
  }
}
