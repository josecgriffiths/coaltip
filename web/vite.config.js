import { defineConfig } from "vite";

// Link previews need absolute URLs. On Vercel, VERCEL_PROJECT_PRODUCTION_URL is the site's production domain;
// SITE_URL can override it (e.g. SITE_URL=https://coaltip.josephcgriffiths.com). Elsewhere the URLs stay relative.
const site = process.env.SITE_URL || (process.env.VERCEL_PROJECT_PRODUCTION_URL ? `https://${process.env.VERCEL_PROJECT_PRODUCTION_URL}` : "");

export default defineConfig({
  base: "./",
  build: { chunkSizeWarningLimit: 1500 },
  plugins: [{ name: "site-url", transformIndexHtml: (html) => html.replaceAll("%SITE_URL%", site.replace(/\/$/, "")) }],
});
