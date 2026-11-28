Feature: The sort and group order that a SAM, BAM or CRAM header declares
  Unmux writes records in input order, whatever --threads is, and writes every record of one read
  together: a single record, a pair of mates, or the record that it takes from each of several
  inputs. So the header of an output that unmux fills with records it builds declares them unsorted
  and grouped by read name, `@HD VN:1.6 SO:unsorted GO:query`, as tools that merge an unmapped BAM
  with its alignments expect. Under --per-record, each record is read alone, so a pair's mates are
  written wherever the input has them and the header claims no grouping. An aligned @RG split
  writes the input's records in input order, so it keeps the input's @HD.

  Background:
    Given a file "r1.fq" containing:
      """
      @q1
      ACGTAAAA
      +
      IIIIIIII
      @q2
      TTTTAAAA
      +
      IIIIIIII
      @q3
      CCCCAAAA
      +
      IIIIIIII
      @q4
      GGGGAAAA
      +
      IIIIIIII
      """
    And a file "r2.fq" containing:
      """
      @q1
      CCCCGGGG
      +
      JJJJJJJJ
      @q2
      CCCCGGGG
      +
      JJJJJJJJ
      @q3
      CCCCGGGG
      +
      JJJJJJJJ
      @q4
      CCCCGGGG
      +
      JJJJJJJJ
      """
    And a file "inter.fq" containing:
      """
      @q1/1
      ACGTAAAA
      +
      IIIIIIII
      @q1/2
      CCCCGGGG
      +
      JJJJJJJJ
      @q2/1
      TTTTAAAA
      +
      IIIIIIII
      @q2/2
      CCCCGGGG
      +
      JJJJJJJJ
      """
    And a file "reads.fa" containing:
      """
      >q1
      ACGTAAAA
      >q2
      TTTTAAAA
      """
    And a file "pairs.sam" containing:
      """
      @HD	VN:1.6
      q1	77	*	0	0	*	*	0	0	ACGTAAAA	IIIIIIII
      q1	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ
      q2	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ
      q2	77	*	0	0	*	*	0	0	TTTTAAAA	IIIIIIII
      """

  Scenario Outline: <inputs> written to <format> at <threads> threads declares its records unsorted and grouped by name
    When I run `unmux <inputs> --out out.<format> --threads <threads>`
    Then the exit code is 0
    And the <what> "out.<format>" contains "@HD	VN:1.6	SO:unsorted	GO:query"

    Examples:
      | inputs      | format | what          | threads |
      | r1.fq r2.fq | sam    | file          | 1       |
      | r1.fq r2.fq | bam    | BAM header of | 8       |
      | inter.fq    | sam    | file          | 8       |
      | inter.fq    | bam    | BAM header of | 1       |
      | r1.fq       | sam    | file          | 1       |
      | pairs.sam   | bam    | BAM header of | 8       |
      | reads.fa    | sam    | file          | 1       |

  Scenario: Per-sample outputs and the unassigned and removed bins declare their records grouped by name
    When I run `unmux r1.fq r2.fq --group bc={s1=ACGT,s2=TTTT,s3=GGGG} --group bc::loc=0:0:4 --pool p --sample one=bc::s1 --sample two=bc::s2 --remove bc::s3=removed.sam --unassigned unassigned.sam --out %sample.bam`
    Then the exit code is 0
    And the records of "unassigned.sam" are:
      """
      q3	77	*	0	0	*	*	0	0	CCCCAAAA	IIIIIIII	RG:Z:p
      q3	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      """
    And the records of "removed.sam" are:
      """
      q4	77	*	0	0	*	*	0	0	GGGGAAAA	IIIIIIII	RG:Z:p
      q4	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      """
    And the BAM header of "one.bam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
    And the BAM header of "two.bam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
    And the file "unassigned.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
    And the file "removed.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"

  Scenario: Two template reads and an unassigned bin sharing the --out file stay grouped by name
    When I run `unmux r1.fq r2.fq --group bc={s1=ACGT} --group bc::loc=0:0:4 --extract a=0:4:end --extract b=1:0:4 --template a b --pool p --sample one=bc::s1 --out out.sam --unassigned out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      q1	77	*	0	0	*	*	0	0	AAAA	IIII	RG:Z:one
      q1	141	*	0	0	*	*	0	0	CCCC	JJJJ	RG:Z:one
      q2	77	*	0	0	*	*	0	0	TTTTAAAA	IIIIIIII	RG:Z:p
      q2	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      q3	77	*	0	0	*	*	0	0	CCCCAAAA	IIIIIIII	RG:Z:p
      q3	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      q4	77	*	0	0	*	*	0	0	GGGGAAAA	IIIIIIII	RG:Z:p
      q4	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      """
    And the file "out.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"

  Scenario: SAM written to standard output declares its records grouped by name
    When I run `unmux pairs.sam`
    Then the exit code is 0
    And stdout contains "@HD	VN:1.6	SO:unsorted	GO:query"

  Scenario Outline: Under --per-record, <inputs> written to <format> declares its records unsorted but not grouped
    When I run `unmux <inputs> --per-record --out out.<format>`
    Then the exit code is 0
    And the <what> "out.<format>" contains "@HD	VN:1.6	SO:unsorted"
    And the <what> "out.<format>" does not contain "GO:"

    Examples:
      | inputs      | format | what          |
      | inter.fq    | sam    | file          |
      | pairs.sam   | bam    | BAM header of |
      | r1.fq r2.fq | sam    | file          |

  Scenario: A paired SAM read apart under --per-record can leave mates apart, so no grouping is claimed
    Given a file "apart.sam" containing:
      """
      @HD	VN:1.6
      q1	77	*	0	0	*	*	0	0	ACGTAAAA	IIIIIIII
      q2	77	*	0	0	*	*	0	0	TTTTAAAA	IIIIIIII
      q1	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ
      q2	141	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ
      """
    When I run `unmux apart.sam --per-record --pool p --out out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      q1	4	*	0	0	*	*	0	0	ACGTAAAA	IIIIIIII	RG:Z:p
      q2	4	*	0	0	*	*	0	0	TTTTAAAA	IIIIIIII	RG:Z:p
      q1	4	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      q2	4	*	0	0	*	*	0	0	CCCCGGGG	JJJJJJJJ	RG:Z:p
      """
    And the file "out.sam" contains "@HD	VN:1.6	SO:unsorted"
    And the file "out.sam" does not contain "GO:query"

  Scenario: An aligned input that --template writes unmapped declares its records unsorted and grouped
    Given a file "aligned.sam" containing:
      """
      @HD	VN:1.6	SO:coordinate
      @SQ	SN:chr1	LN:1000
      q1	0	chr1	100	60	8M	*	0	0	ACGTAAAA	IIIIIIII
      q2	16	chr1	200	60	8M	*	0	0	TTTTAAAA	IIIIIIII
      """
    When I run `unmux aligned.sam --pool p --extract a=0:0:4 --template a --out out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      q1	4	*	0	0	*	*	0	0	ACGT	IIII	RG:Z:p
      q2	4	*	0	0	*	*	0	0	TTTT	IIII	RG:Z:p
      """
    And the file "out.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
    And the file "out.sam" does not contain "SO:coordinate"

  Scenario: An aligned @RG split keeps the input's coordinate sort order in each output and bin
    Given a file "aligned.sam" containing:
      """
      @HD	VN:1.6	SO:coordinate
      @SQ	SN:chr1	LN:1000
      @RG	ID:rg1	SM:sampleA
      @RG	ID:rg2	SM:sampleB
      q1	0	chr1	100	60	8M	*	0	0	ACGTAAAA	IIIIIIII	RG:Z:rg1
      q2	0	chr1	200	60	8M	*	0	0	TTTTAAAA	IIIIIIII	RG:Z:rg2
      q3	0	chr1	300	60	8M	*	0	0	CCCCAAAA	IIIIIIII	RG:Z:ghost
      """
    When I run `unmux aligned.sam --group rg=@RG --sample-from-group rg --out out/%sample.bam --unassigned out/unassigned.sam`
    Then the exit code is 0
    And the BAM header of "out/rg1.bam" contains "@HD	VN:1.6	SO:coordinate"
    And the BAM header of "out/rg1.bam" does not contain "GO:"
    And the BAM header of "out/rg2.bam" contains "@HD	VN:1.6	SO:coordinate"
    And the file "out/unassigned.sam" contains "@HD	VN:1.6	SO:coordinate"
    And the file "out/unassigned.sam" does not contain "GO:"

  Scenario: An aligned @RG split keeps the input's grouping by name
    Given a file "aligned.sam" containing:
      """
      @HD	VN:1.6	SO:unsorted	GO:query
      @SQ	SN:chr1	LN:1000
      @RG	ID:rg1	SM:sampleA
      q1	99	chr1	100	60	8M	=	150	58	ACGTAAAA	IIIIIIII	RG:Z:rg1
      q1	147	chr1	150	60	8M	=	100	-58	TTTTAAAA	IIIIIIII	RG:Z:rg1
      """
    When I run `unmux aligned.sam --group rg=@RG --sample-from-group rg --out out/%sample.sam`
    Then the exit code is 0
    And the file "out/rg1.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
