# Changelog

## Unreleased

`fillet` and `fillet_with` at the defaults give a different solid than 2.3.1 where two
rounds meet across a sharp edge of the other convexity. The rounds now meet in a miter,
the corner users more commonly expect. Rounding both edges in one call then gives the
same solid as rounding them one after the other. For the swept corner use
`FilletOptions::default().corner_other(CornerOther::Sweep)` with a constant circular fillet.

Fillets and chamfers have `corner_other` and `corner_same` settings, both defaulting
to `Miter`. A swept chamfer corner returns `Error::Unsupported`.

At a short free edge a chamfer now extends to the miter instead of stopping square
at the upright. A miter that runs off the shared face or over a hole can return
`Error::Unsupported`. A miter at a cylindrical wall also refuses if another end
in the same connected group cannot be sewn. Separate groups can still use cutting tools.

A kink at or below the chain angle belongs to one blend, even when both edges
are selected. The ball follows the chain around the kink as in 2.3.1, including
on a bowed rim. `corner_other` applies only between separate blends.
