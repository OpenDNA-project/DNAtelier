# The ping counter (a Cloudflare Worker)

DNAtelier's automatic start-up check (at most once a day) will send one anonymous ping here: `POST {"v": "0.9.12"}`.
The Worker adds 1 to the row of today (UTC) and that version, and answers `204`. It keeps **no IP address, no ID, no log**.
Only plain `x.y.z` versions are counted (a pre-release such as `0.9.12-rc1` is answered `400`, and the app ignores that). The count is "check-ins per day per version": a pulse, not an exact number (light users count less, and anyone can send a fake ping).
It is deployed at `https://dnatelier-count.dnatelier.workers.dev` (December 2026). Nothing in the app sends it yet: that is the next change.

| File | What it is |
|---|---|
| `index.js` | The Worker: checks the body is a version number, then does one database upsert. |
| `schema.sql` | The one table: `pings(day, version, n)`. |
| `wrangler.toml` | Name, database link, request logging off. |

Cost: the free plans are enough (100,000 requests a day for Workers; 100,000 row writes a day for the D1 database). No card is asked for the free plan.
Past the limit a ping fails and the app ignores it.

## Setup, once (about 20 minutes)

Cloudflare's pages change now and then: if a button has moved, the name written here is what to look for.

### 1. The account (you do this, with the project address)

1. Open <https://dash.cloudflare.com/sign-up> and sign up with the **project** e-mail (`opendnaproject@gmail.com`), not a personal one.
2. Open the verification e-mail and click its link. Choose the **Free** plan if asked.
3. Turn on two-factor sign-in (profile icon, *My Profile*, *Authentication*): this account will own the address in every released exe.

### 2. The tools

1. Install Node.js (LTS) from <https://nodejs.org>, then open a new PowerShell window and check:

   ```powershell
   node -v
   ```

2. Go to this folder. Every command below runs here:

   ```powershell
   cd D:\GitHub_Projects\DNAtelier\worker
   ```

3. Sign in to Cloudflare from the command line. A browser tab opens: press *Allow*.

   ```powershell
   npx wrangler login
   ```

### 3. The database

1. Create it. The answer contains a line `database_id = "..."`: copy the id.

   ```powershell
   npx wrangler d1 create dnatelier-count
   ```

2. (If wrangler offers to add the database to `wrangler.toml` by itself, answer no: the file already has it.) Paste that id in `wrangler.toml`, in place of `PASTE-THE-ID-PRINTED-BY-wrangler-d1-create`. The id is not a secret (it is useless without your
   login), so it is committed with the file.
3. Create the table in the online database (`--remote` matters: without it only a throwaway local copy is made):

   ```powershell
   npx wrangler d1 execute dnatelier-count --remote --file=schema.sql
   ```

### 4. Deploy

```powershell
npx wrangler deploy
```

The first time, wrangler asks you to **register a `workers.dev` subdomain**: choose a project name such as `opendna`, never your own name,
because it becomes part of the address in every released exe. The answer ends with the address, like
`https://dnatelier-count.opendna.workers.dev`. **Give that address to Claude: it goes in `PING_URL` in `app/project.py`.**

### 5. Check it (with a version nobody uses, so the test is easy to delete)

```powershell
'{"v":"0.0.1"}' | Set-Content -NoNewline ping.json
curl.exe -i -X POST --data-binary "@ping.json" https://dnatelier-count.opendna.workers.dev
```

Expected: `HTTP/1.1 204`. Then these must be refused:

```powershell
curl.exe -i https://dnatelier-count.opendna.workers.dev
'{"v":"hello"}' | Set-Content -NoNewline ping.json
curl.exe -i -X POST --data-binary "@ping.json" https://dnatelier-count.opendna.workers.dev
```

The first answers `405` (not a POST), the second `400` (not a version). Use your own address in all three.
Then look at the table, and delete the test row:

```powershell
npx wrangler d1 execute dnatelier-count --remote --command "SELECT day, version, n FROM pings"
npx wrangler d1 execute dnatelier-count --remote --command "DELETE FROM pings WHERE version = '0.0.1'"
Remove-Item ping.json
```

### 6. Check that logging is off

In the dashboard open *Workers & Pages*, then `dnatelier-count`, then *Observability*: logs must be disabled (`wrangler.toml` asks for that).
Cloudflare still sees the sender's IP address while it answers, as every host does; the Worker never reads or stores it.

## Reading the counts (only you can)

```powershell
npx wrangler d1 execute dnatelier-count --remote --command "SELECT day, version, n FROM pings ORDER BY day DESC, version DESC LIMIT 30"
```

Total per day: `SELECT day, SUM(n) FROM pings GROUP BY day ORDER BY day DESC`.

## Changing it later

Edit `index.js`, then run `npx wrangler deploy` again. The address does not change. If the Worker is ever deleted or the address changes,
the old versions of the app simply fail to ping and carry on.
