Feature: A --remove rule reads the tags of a read that mode=nearest leaves unsettled
  Under mode=nearest, the default, a read whose best tag does not beat another tag of the group by
  delta matches no tag of that group, so the group neither assigns nor tags it. A --remove rule
  still reads such a read: a whole-group rule removes it on any match within dist, and a rule on
  one tag removes it when that tag is a contender, its best match costing less than the group's
  best cost plus delta, as the tags tied at the best cost are under the default delta=1. A rule on
  a tag that another tag beats outright does not remove the read, though its tag also matched
  within dist. Removal takes precedence over find bounds, so a tie that a find bound would leave
  unassigned as nearest_tie is removed when a rule reads one of its contenders, and the groups
  after it are still matched for its --qc-tag slug. Under mode=all a rule reads only the best
  match, which a tie-break settles.

  Background:
    Given a file "r1.fq" containing:
      """
      @win
      TTTTGAACCGGTTTTT
      +
      IIIIIIIIIIIIIIII
      @tie
      TTTTGAACCGTTTTTT
      +
      IIIIIIIIIIIIIIII
      @none
      TTTTTTTTTTTTTTTT
      +
      IIIIIIIIIIIIIIII
      """
    And a file "r2.fq" containing:
      """
      @win
      CCCCAAAA
      +
      JJJJJJJJ
      @tie
      GGGGAAAA
      +
      JJJJJJJJ
      @none
      AAAACCCC
      +
      JJJJJJJJ
      """

  Scenario Outline: a tied pair that findOne would leave unassigned is removed by a rule on one of its tags, from paired FASTQ on <threads> threads
    # In [4,11), @win holds tag a exactly with tag b one substitution away, and @tie is one substitution from both.
    When I run `unmux r1.fq r2.fq --pool p --group bc={a=AACCGG,b=GAACCC} --group bc::loc=0:4:11,dist=1,findOne --group lk={l=AAAA} --group lk::loc=1:4:8,minFindsPerGroup=1 --sample-from-group bc --out %sample.sam --remove bc::b=removed.sam --unassigned un.sam --qc-tag --threads <threads> --metrics-summary sum.tsv --metrics-unassigned un.tsv`
    Then the exit code is 0
    And the records of "a.sam" are:
      """
      win	77	*	0	0	*	*	0	0	TTTTGAACCGGTTTTT	IIIIIIIIIIIIIIII	ZS:Z:{"v":1,"outcome":"assigned","sample":"a","sub_sample":null,"groups":[{"g":"bc","tag":"AACCGG","loc":"0:5:11","obs":"AACCGG","sub":0,"ind":0},{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}	RG:Z:a
      win	141	*	0	0	*	*	0	0	CCCCAAAA	JJJJJJJJ	ZS:Z:{"v":1,"outcome":"assigned","sample":"a","sub_sample":null,"groups":[{"g":"bc","tag":"AACCGG","loc":"0:5:11","obs":"AACCGG","sub":0,"ind":0},{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}	RG:Z:a
      """
    And the records of "removed.sam" are:
      """
      tie	77	*	0	0	*	*	0	0	TTTTGAACCGTTTTTT	IIIIIIIIIIIIIIII	ZS:Z:{"v":1,"outcome":"removed","rule":"bc::b","group":"bc","tag":"GAACCC","groups":[{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}	RG:Z:p
      tie	141	*	0	0	*	*	0	0	GGGGAAAA	JJJJJJJJ	ZS:Z:{"v":1,"outcome":"removed","rule":"bc::b","group":"bc","tag":"GAACCC","groups":[{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}	RG:Z:p
      """
    And the records of "un.sam" are:
      """
      none	77	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTT	IIIIIIIIIIIIIIII	ZS:Z:{"v":1,"outcome":"unassigned","reason":"find_constraint","group":"bc","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}	RG:Z:p
      none	141	*	0	0	*	*	0	0	AAAACCCC	JJJJJJJJ	ZS:Z:{"v":1,"outcome":"unassigned","reason":"find_constraint","group":"bc","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}	RG:Z:p
      """
    And the file "sum.tsv" contains "p	3	1	0	1	1	0.333333	0.000000	16,8"
    And the file "un.tsv" is:
      """
      pool	reason	group	stream	reads	frac_of_pool
      p	min_finds_per_group	bc		1	0.333333
      """
    And stderr does not contain "nearest_tie"

    Examples:
      | threads |
      | 1       |
      | 8       |

  Scenario Outline: a tied pair that findOne would leave unassigned is removed by a rule on one of its tags, from a paired BAM on <threads> threads
    When I run `unmux r1.fq r2.fq --pool p --out pairs.bam`
    Then the exit code is 0
    When I run `unmux pairs.bam --pool p --group bc={a=AACCGG,b=GAACCC} --group bc::loc=0:4:11,dist=1,findOne --group lk={l=AAAA} --group lk::loc=1:4:8,minFindsPerGroup=1 --sample-from-group bc --out %sample.sam --remove bc::b=removed.sam --unassigned un.sam --qc-tag --threads <threads> --metrics-summary sum.tsv --metrics-unassigned un.tsv`
    Then the exit code is 0
    And the records of "a.sam" are:
      """
      win	77	*	0	0	*	*	0	0	TTTTGAACCGGTTTTT	IIIIIIIIIIIIIIII	RG:Z:a	ZS:Z:{"v":1,"outcome":"assigned","sample":"a","sub_sample":null,"groups":[{"g":"bc","tag":"AACCGG","loc":"0:5:11","obs":"AACCGG","sub":0,"ind":0},{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}
      win	141	*	0	0	*	*	0	0	CCCCAAAA	JJJJJJJJ	RG:Z:a	ZS:Z:{"v":1,"outcome":"assigned","sample":"a","sub_sample":null,"groups":[{"g":"bc","tag":"AACCGG","loc":"0:5:11","obs":"AACCGG","sub":0,"ind":0},{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}
      """
    And the records of "removed.sam" are:
      """
      tie	77	*	0	0	*	*	0	0	TTTTGAACCGTTTTTT	IIIIIIIIIIIIIIII	RG:Z:p	ZS:Z:{"v":1,"outcome":"removed","rule":"bc::b","group":"bc","tag":"GAACCC","groups":[{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}
      tie	141	*	0	0	*	*	0	0	GGGGAAAA	JJJJJJJJ	RG:Z:p	ZS:Z:{"v":1,"outcome":"removed","rule":"bc::b","group":"bc","tag":"GAACCC","groups":[{"g":"lk","tag":"AAAA","loc":"1:4:8","obs":"AAAA","sub":0,"ind":0}]}
      """
    And the records of "un.sam" are:
      """
      none	77	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTT	IIIIIIIIIIIIIIII	RG:Z:p	ZS:Z:{"v":1,"outcome":"unassigned","reason":"find_constraint","group":"bc","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}
      none	141	*	0	0	*	*	0	0	AAAACCCC	JJJJJJJJ	RG:Z:p	ZS:Z:{"v":1,"outcome":"unassigned","reason":"find_constraint","group":"bc","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}
      """
    And the file "sum.tsv" contains "p	3	1	0	1	1	0.333333	0.000000	16,8"
    And the file "un.tsv" is:
      """
      pool	reason	group	stream	reads	frac_of_pool
      p	min_finds_per_group	bc		1	0.333333
      """
    And stderr does not contain "nearest_tie"

    Examples:
      | threads |
      | 1       |
      | 8       |

  Scenario Outline: a rule on <rule> removes a read that nearest leaves tied
    When I run `unmux r1.fq --group bc={a=AACCGG,b=GAACCC} --group bc::loc=0:4:11,dist=1 --sample-from-group bc --out %sample.fq --remove <rule>=removed.fq --unassigned un.fq`
    Then the exit code is 0
    And the file "removed.fq" contains "@tie"
    And the file "un.fq" does not contain "@tie"
    And the file "un.fq" contains "@none"

    Examples:
      | rule  |
      | bc::a |
      | bc::b |
      | bc    |

  Scenario: a rule on a tag that another tag beats outright does not remove the read, though its tag matched within dist
    # In @win, tag b matches [4,10) with one substitution, but tag a matches [5,11) exactly and wins.
    When I run `unmux r1.fq --group bc={a=AACCGG,b=GAACCC} --group bc::loc=0:4:11,dist=1 --sample-from-group bc --out %sample.fq --remove bc::b=removed.fq --unassigned un.fq`
    Then the exit code is 0
    And the file "a.fq" contains "@win"
    And the file "removed.fq" does not contain "@win"
    And the file "removed.fq" contains "@tie"

  Scenario Outline: under delta=<delta> a rule on <rule> sends a read with tags at zero, one and two substitutions to <file>
    Given a file "d.fq" containing:
      """
      @r
      AAAACCCC
      +
      IIIIIIII
      """
    # AAAA holds tag a exactly, tag b with one substitution and tag d with two, so delta=2 leaves a and b as contenders.
    When I run `unmux d.fq --group bc={a=AAAA,b=AAAT,d=AATT} --group bc::loc=0:0:4,dist=2,delta=<delta> --remove <rule>=removed.fq --out out.fq`
    Then the exit code is 0
    And the file "<file>" contains "@r"

    Examples:
      | delta | rule  | file       |
      | 2     | bc::b | removed.fq |
      | 2     | bc::d | out.fq     |
      | 2     | bc    | removed.fq |
      | 1     | bc::b | out.fq     |
      | 1     | bc::a | removed.fq |

  Scenario Outline: under <mode> a rule on <rule> sends a read one deletion from both tags to <file>
    Given a file "m.fq" containing:
      """
      @r1
      ACGTATGGCCCCTTTT
      +
      IIIIIIIIIIIIIIII
      """
    # Deleting the last base of either tag leaves ACGTA, and mode=all breaks the tie for tag a, declared first.
    When I run `unmux m.fq --group bc={a=ACGTAC,b=ACGTAG} --group bc::dist=0:1,loc=0:0:8,<mode> --remove <rule>=removed.fq --out out.fq`
    Then the exit code is 0
    And the file "<file>" contains "@r1"

    Examples:
      | mode         | rule  | file       |
      | mode=all     | bc::a | removed.fq |
      | mode=all     | bc::b | out.fq     |
      | mode=nearest | bc::a | removed.fq |
      | mode=nearest | bc::b | removed.fq |
