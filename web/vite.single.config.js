// Build used by `npm run build:single`: one JS bundle (no lazy chunks) so it can be inlined into a single HTML file.
import { defineConfig } from "vite";

export default defineConfig({
  base: "./",
  publicDir: false,
  build: {
    outDir: "dist-single",
    chunkSizeWarningLimit: 3000,
    rollupOptions: { output: { inlineDynamicImports: true } },
  },
});
