# PASS usage collector

A small Cloudflare Worker with a D1 database that counts, for users who opted in,
which features are used and what kinds of file are loaded. It is optional: without
it the website shows no consent card and sends nothing.

## What is collected

The browser sends nothing until the user presses **Accept**, and nothing at all if
the browser signals Global Privacy Control. Two kinds of message exist:

```json
{"v":1,"load":{"outcome":"ok","size":"50-100MB","ms1":"1001-5000","ms2":"5001-20000","gzip":"no","profile":"no","polarity":"positive","instrument":"thermo-q-exactive"}}
{"v":1,"feature":"mirror"}
```

- One `load` message per file the user opens (never for the built-in example).
- One `feature` message the first time a feature is used during a visit, so a
  feature total means "visits that used it", not clicks.
- Every value comes from a fixed list (`web/js/telemetry.js`). Sizes and counts
  are ranges; instrument model names are reduced to a family.

Not collected: file names, file content, results, error messages, user or session
identifiers, cookies.

The database holds one table, `(day, field, value, n)`: daily totals. Fields of a
load are counted separately, so they cannot be joined back into a description of
one file. The Worker stores no IP address, user agent or request, and logging is
disabled in `wrangler.toml`. The IP address is used only as the key of
Cloudflare's in-memory rate limiter (60 requests per minute). As with any web
host, Cloudflare itself processes IP addresses to deliver requests.

## Deploy

You need a Cloudflare account (the free plan is enough) and Node.js 22.12 or newer.
Run these in this directory.

1. Sign in: `npx wrangler login`
2. Create the database: `npx wrangler d1 create pass-usage`
3. In `wrangler.toml`, put the printed id in `database_id`, and set
   `ALLOWED_ORIGIN` to the website's origin, for example
   `https://your-name.github.io` (no path, no trailing slash). Requests from other
   origins are refused. This deters casual misuse; it is not authentication.
4. Create the table: `npx wrangler d1 execute pass-usage --remote --file=schema.sql`
5. Deploy: `npx wrangler deploy`, and note the printed `https://….workers.dev` address.
6. Set the report password, a long random string:
   `npx wrangler secret put REPORT_TOKEN`
   (generate one with `node -e "console.log(crypto.randomUUID() + crypto.randomUUID())"`).

## Switch it on in the website

In the GitHub repository, open **Settings → Secrets and variables → Actions →
Variables** and add a repository variable `COLLECTOR_URL` with the Worker address.
Then run the **Deploy website** workflow (or push a version tag). The workflow
writes the address into `web/js/config.js` and allows its origin in the page's
Content-Security-Policy; it fails if either edit cannot be made.

To switch statistics off again, delete the variable and redeploy.

## Read the numbers

```sh
COLLECTOR_URL=https://pass-usage.example.workers.dev REPORT_TOKEN=… node report.js
node report.js --from 2026-01-01 --to 2026-03-31
```

In PowerShell set the variables with `$env:COLLECTOR_URL = '…'` and
`$env:REPORT_TOKEN = '…'`. The default range is the last 30 days (UTC). The same
data is available as JSON from `GET /report?from=…&to=…` with the header
`Authorization: Bearer <REPORT_TOKEN>`.

Anyone can send made-up messages with a forged `Origin`, so treat the totals as
indicative.

## Retention

A daily trigger deletes totals older than `RETENTION_DAYS` (400 by default).

## Tests

`node --test`

## Legal note

This is not legal advice. Consent requirements and privacy notices depend on where
you and your users are (for example the GDPR and ePrivacy rules in the EU and UK).
Check what applies to you, including whether you need a published privacy notice
naming a contact and Cloudflare as processor, before switching collection on.
