# The usage count is a separate ping, never the release lookup

Once a day, at the automatic start-up check, DNAtelier sends the project's Counter one anonymous Ping: a POST
holding the version number and nothing else. It is a request of its own, beside the question to GitHub. We
chose this over making the Counter answer "what is the latest release" itself (which would have counted every
check with no extra request) because the updater trusts GitHub and only GitHub: a Counter in the middle could,
if its Cloudflare account were ever compromised, point every user at a different release. The update check
stays direct to `api.github.com`, and the Counter is never asked for anything.

## Consequences

- The count is a pulse, not a census. There is no ID, so unique users cannot be counted; someone who opens the
  app every third day counts once in three days; anyone who finds the address can send fake pings.
- Cloudflare sees the sender's IP address while it answers, as any host does. The Counter reads and stores no IP
  and keeps no log (request logging is off); it stores one number per UTC day and version. Only the owner reads it.
- The address is written into every release (`project.PING_URL`). If it ever dies, old versions fail silently.
- The Updates setting turns both the check and the Ping off, and the manual "Check for Updates" and the command
  line never send it. The Counter refuses anything that is not a plain `x.y.z` version.
- Anything added to what a Ping carries (an operating system, a language) changes a promise made on the privacy page and
  needs its own decision here.
