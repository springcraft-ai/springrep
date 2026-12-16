# Changelog

## Unreleased

`fillet` and `fillet_with` at the defaults give a different solid than 2.3.1 where two
rounds meet across a sharp edge of the other convexity. The rounds now meet in a miter,
the corner users more commonly expect. Rounding both edges in one call then gives the
same solid as rounding them one after the other. For the swept corner use
`FilletOptions::default().corner_other(CornerOther::Sweep)` with a constant circular fillet.

Fillets and chamfers have `corner_other` and `corner_same` settings, both defaulting
to `Miter`. A swept chamfer corner returns `Error::Unsupported`.
