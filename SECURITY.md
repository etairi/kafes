# Security policy

## Reporting a vulnerability

Please report vulnerabilities privately, through GitHub's private vulnerability reporting on
this repository (the tab Security, then Report a vulnerability), and not in a public issue. We
will acknowledge the report, and agree with you on a fix and on the time of its disclosure.

A vulnerability here is a gap between what the documentation of a crate promises and what it
does: for example a proof that verifies for a false evaluation claim, an opening of one
commitment to two different polynomials, a decoder that accepts an encoding its documentation
says it refuses, or a panic where the documentation promises an error.

The crates make no constant-time claim beyond what their documentation states, and Greyhound's
proofs are not zero knowledge, so timing differences and what a proof reveals about the
polynomial are not vulnerabilities by themselves.

## Supported versions

Fixes go into a new release of the latest minor version of each crate.
