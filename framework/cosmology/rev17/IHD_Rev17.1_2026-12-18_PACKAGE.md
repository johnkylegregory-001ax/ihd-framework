# IHD Revision 17.1 package record — binary repair

Revision 17.1 was originally committed on 18 December 2026 with Markdown, manifests, and checksums only because the then-used write path did not carry the chat binary artifacts.

This limitation is repaired by the 19 December 2026 archive commit, which adds the exact validated binary files whose hashes were already recorded.

## Canonical files now present in GitHub

- `analysis/revision/IHD_Revision_17.1.pdf`
- `analysis/notebooks/rev17_1/IHD_Rev17.1_2026-12-18_Notebooks.zip`
- `analysis/revision/IHD_Revision_17.1.md`
- `analysis/revision/IHD_Rev17.1_2026-12-18_MANIFEST.md`
- `analysis/notebooks/rev17_1/README.md`

## Verified original checksums

- PDF SHA-256: `ef441e649c04ee7e7591830ab7e344fec39a662f662022ce0be34ffc81026516`
- notebook ZIP SHA-256: `f8cd3bb78f7823b7e68a1311f2af74e822a97a9bd6679c4e94cd9641efa04c75`

The repaired commit uses the original bytes; the hashes match the Rev. 17.1 record exactly.
