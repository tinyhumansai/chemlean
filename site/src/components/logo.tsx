/** Water, at its real angle of 104.5 degrees, as a check mark. */
export function Logo({ className }: { className?: string }) {
  return (
    <svg viewBox="-1.7 4.1 29.1 23.6" className={className} aria-hidden>
      <path
        d="M1.45 18.41L12 23L24.31 7.24"
        fill="none"
        stroke="currentColor"
        strokeWidth="3.9"
      />
      <circle cx="1.45" cy="18.41" r="3.1" fill="currentColor" />
      <circle cx="24.31" cy="7.24" r="3.1" fill="currentColor" />
      <circle cx="12" cy="23" r="4.7" fill="#e5484d" />
    </svg>
  )
}
