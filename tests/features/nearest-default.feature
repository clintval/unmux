Feature: mode=nearest is the default
  A group with no mode matches as under mode=nearest with delta=1: a read whose best tag does not
  beat the best match of another tag by delta matches no tag, though a whole-group --remove still
  removes it, delta applies without being written, and the find bounds count only the match
  nearest keeps. The tag collision check follows mode=nearest's rules, warning about a pair that
  one read can match within dist and refusing only a pair it matches exactly. Written out,
  mode=all still assigns such a read by tie-break and counts every match, and its refusals and
  warnings point at removing it to leave such reads unassigned. A setting that only mode=all can
  honor, such as delta=0 or a minFindsPerGroup above 1, is refused by default with a pointer to
  mode=all.

  Background:
    Given a file "reads.fq" containing:
      """
      @tie
      AATTCCCC
      +
      IIIIIIII
      @win
      TGAGCCCC
      +
      IIIIIIII
      """

  Scenario: a read that two tags match equally well is left unassigned, and the pair is only warned about
    # AATT is two substitutions from both AAAA and TTTT.
    When I run `unmux reads.fq --group g={s1=AAAA,s2=TTTT} --group g::loc=0:0:4,dist=2 --sample-from-group g --out %sample.fq --unassigned un.fq`
    Then the exit code is 0
    And stderr contains "group `g`: tags `AAAA` and `TTTT` can both match one read within dist=2"
    And stderr contains "mode=nearest leaves ambiguous reads unassigned unless delta separates them"
    And the file "un.fq" contains "@tie"
    And the file "s1.fq" does not contain "@tie"

  Scenario: written out, mode=all refuses the same pair and points at removing it
    When I run `unmux reads.fq --group g={s1=AAAA,s2=TTTT} --group g::loc=0:0:4,dist=2,mode=all --sample-from-group g --out %sample.fq --unassigned un.fq`
    Then the exit code is 1
    And stderr contains "with mode=all this silently mis-assigns reads: separate the tags, lower dist, or remove mode=all to leave such reads unassigned, with warnings that list the colliding pairs"
    And a file "un.fq" does not exist

  Scenario: a read that two tags of a whole-group --remove match equally well is removed, as under mode=all
    Given a file "both.fq" containing:
      """
      @both
      AAAACCCCGGGGTTTT
      +
      IIIIIIIIIIIIIIII
      @one
      AAAAGGGGTTTTGGGG
      +
      IIIIIIIIIIIIIIII
      """
    When I run `unmux both.fq --group ad={x=AAAA,y=CCCC} --remove ad=removed.fq --out out.fq`
    Then the exit code is 0
    And the file "removed.fq" contains "@both"
    And the file "removed.fq" contains "@one"
    And the file "out.fq" does not contain "@both"
    When I run `unmux both.fq --group ad={x=AAAA,y=CCCC} --group ad::mode=all --remove ad=removed.fq --out out.fq`
    Then the exit code is 0
    And the file "removed.fq" contains "@both"
    And the file "out.fq" does not contain "@both"

  Scenario Outline: delta applies without a mode, so delta=<delta> sends a one-gap winner to <file>
    # TGAGC is exact in @win, and TGAGA is one substitution away.
    When I run `unmux reads.fq --group g={s1=TGAGC,s2=TGAGA} --group g::loc=0:0:5,dist=1,delta=<delta> --sample-from-group g --out %sample.fq --unassigned un.fq`
    Then the exit code is 0
    And the file "<file>" contains "@win"

    Examples:
      | delta | file   |
      | 1     | s1.fq  |
      | 2     | un.fq  |

  Scenario: a minFindsPerGroup above 1 is refused by default, and mode=all counts every match toward it
    When I run `unmux reads.fq --group g={s1=AAAA} --group g::minFindsPerGroup=2 --out out.fq`
    Then the exit code is 1
    And stderr contains "group `g`: minFindsPerGroup=2 can never be met under mode=nearest, the default, which settles on one match per group; set mode=all to count every match"
    And a file "out.fq" does not exist
    When I run `unmux reads.fq --group g={s1=AAAA} --group g::minFindsPerGroup=2,mode=all --out out.fq`
    Then the exit code is 0

  Scenario: delta=0 is refused by default and allowed under mode=all
    When I run `unmux reads.fq --group g={s1=AAAA} --group g::delta=0 --out out.fq`
    Then the exit code is 1
    And stderr contains "group `g` sets delta=0, but under mode=nearest, the default, delta must be at least 1 (its default), as mode=nearest leaves a tie unassigned; set mode=all to break ties instead"
    And a file "out.fq" does not exist
    When I run `unmux reads.fq --group g={s1=AAAA} --group g::delta=0,mode=all --out out.fq`
    Then the exit code is 0
