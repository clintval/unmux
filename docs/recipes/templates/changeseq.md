Join each read pair end to end, as CIRCLE-seq and CHANGE-seq align it: R1 reverse-complemented, then R2.

**Data:** the CHANGE-seq pipeline's test libraries, {{treated}} treated pairs and {{control}} control pairs:

{{links}}

{{inputs}}

{{merge}}

{{card}}

- The `~` reverse-complements the R1 stream, its qualities reversed with it.
- The `+` joins the two streams into one read, named for the pair without its comment.
- Every joined read of both libraries equals what {{merge_link}} writes, bases and qualities.
