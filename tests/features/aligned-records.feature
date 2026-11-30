Feature: Records of an aligned input keep their alignments in SAM and BAM output
  A SAM, BAM or CRAM input whose header lists reference sequences (@SQ) is aligned. Where unmux
  writes one of its records as read, to SAM or BAM output with no --template to rewrite it, the
  record keeps its alignment: its flag, RNAME, POS, MAPQ, CIGAR, mate fields, TLEN and alignment
  tags, with its bases and qualities in the reference orientation the input holds them in. The
  output keeps the input's @HD, sort and group order included, and its @SQ, @PG and @CO lines, and
  gains an unmux @PG; its @RG lines are the ones unmux writes, as each record's RG is. A run that
  would write such records to CRAM is refused before any file is written, as the CRAM writer would
  rewrite their mate fields; write SAM or BAM and convert it afterwards. Records that --template
  builds have new bases and are written unmapped with MAPQ 0, to CRAM too, and FASTX output is
  unchanged.

  Background:
    Given a file "aligned.sam" containing:
      """
      @HD	VN:1.6	SO:coordinate
      @SQ	SN:chr1	LN:3000	M5:e1a82f39b96c07c57c14cfb6ec9e0caa
      @RG	ID:x	SM:y
      @PG	ID:bwa	PN:bwa	VN:0.7.17
      @CO	aligned for a test
      f	0	chr1	1	60	8M	*	0	0	TTTCCTCA	ABCDEFGH	MD:Z:8	NM:i:0	RG:Z:x
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	MD:Z:4C3	NM:i:1	RG:Z:x
      u	0	chr1	41	60	8M	*	0	0	AAATAGTA	IIIIIIII	MD:Z:8	NM:i:0	RG:Z:x
      """
    And the test file "ref.fa"
    And the test file "ref.fa.fai"

  Scenario Outline: Forward and reverse records written to <format> keep their alignments under the input's header
    When I run `unmux aligned.sam --pool p --out out.<format> --threads <threads>`
    Then the exit code is 0
    And the records of "out.<format>" are:
      """
      f	0	chr1	1	60	8M	*	0	0	TTTCCTCA	ABCDEFGH	MD:Z:8	NM:i:0	RG:Z:p
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	MD:Z:4C3	NM:i:1	RG:Z:p
      u	0	chr1	41	60	8M	*	0	0	AAATAGTA	IIIIIIII	MD:Z:8	NM:i:0	RG:Z:p
      """
    And the <what> "out.<format>" contains "@HD	VN:1.6	SO:coordinate"
    And the <what> "out.<format>" contains "@SQ	SN:chr1	LN:3000	M5:e1a82f39b96c07c57c14cfb6ec9e0caa"
    And the <what> "out.<format>" contains "@PG	ID:bwa	PN:bwa	VN:0.7.17"
    And the <what> "out.<format>" contains "PP:bwa"
    And the <what> "out.<format>" contains "@CO	aligned for a test"
    And the <what> "out.<format>" contains "@RG	ID:p	SM:p	LB:p"
    And the <what> "out.<format>" does not contain "@RG	ID:x"

    Examples:
      | format | what          | threads |
      | sam    | file          | 1       |
      | sam    | file          | 8       |
      | bam    | BAM header of | 1       |
      | bam    | BAM header of | 8       |

  Scenario Outline: A run whose <output> would hold aligned records in CRAM is refused before any file is written
    When I run `unmux aligned.sam --pool p <flags>`
    Then the exit code is 1
    And stderr contains "writing aligned records to CRAM is not supported, and <detail>; write SAM or BAM and convert it afterwards (e.g. `samtools view -C -T ref.fa`)"
    And a file "<file>" does not exist
    And a file "<other>" does not exist

    Examples:
      | output           | flags                                                                                                                                   | detail                                         | file     | other    |
      | --out            | --out out.cram                                                                                                                          | --out would write them to "out.cram"           | out.cram | out.cram |
      | per-sample --out | --group bc={one=TTTC} --group bc::loc=0:0:4 --sample-from-group bc --out %sample.cram                                                   | --out would write them to "one.cram"           | one.cram | one.cram |
      | --unassigned bin | --group bc={one=TTTC} --group bc::loc=0:0:4 --sample one=bc::one --extract r=0:4:end --template r --out out.cram --unassigned un.cram  | --unassigned would write them to "un.cram"     | un.cram  | out.cram |
      | --remove bin     | --group bc={one=TTTC,two=ATGC} --group bc::loc=0:0:4 --sample one=bc::one --remove bc::two=rm.cram --out out.bam                       | --remove bc::two would write them to "rm.cram" | rm.cram  | out.bam  |

  Scenario: Records that a template builds are written unmapped to CRAM, as they have no alignment to keep
    When I run `unmux aligned.sam --pool p --extract r=0:0:4 --template r --out out.cram`
    Then the exit code is 0
    When I run `unmux out.cram --pool q --out back.sam`
    Then the exit code is 0
    And the records of "back.sam" are:
      """
      f	4	*	0	0	*	*	0	0	TTTC	ABCD	RG:Z:q
      r	4	*	0	0	*	*	0	0	ATGC	HGFE	RG:Z:q
      u	4	*	0	0	*	*	0	0	AAAT	IIII	RG:Z:q
      """

  Scenario: A reference-compressed CRAM input read a record at a time keeps its alignments in SAM
    Given the test file "aligned.htslib-3.1.cram"
    When I run `unmux aligned.htslib-3.1.cram --pool p --reference ref.fa --per-record --out out.sam`
    Then the exit code is 0
    And the file "out.sam" contains "@HD	VN:1.6	SO:coordinate"
    And the file "out.sam" contains "b13770	99	chr1	1	60	60M	=	15	74	TTTCCTCATGCAATTCATAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG	F:F#,F###:::#F##F,FFF,F#:::FF,#F:F#F,:#:#:F##,#,F:#:FF:FF,:,	MC:Z:60M	MD:Z:17A42	NM:i:1	RG:Z:p"

  Scenario: Per-sample outputs and the bins of a demultiplexed aligned input keep the alignments
    When I run `unmux aligned.sam --pool p --group bc={one=TTTC,two=ATGC} --group bc::loc=0:0:4 --sample one=bc::one --remove bc::two=out/removed.sam --unassigned out/unassigned.sam --out out/%sample.bam`
    Then the exit code is 0
    # The reverse-strand record matches its barcode as sequenced, ATGC, and is written as aligned.
    And the records of "out/one.bam" are:
      """
      f	0	chr1	1	60	8M	*	0	0	TTTCCTCA	ABCDEFGH	MD:Z:8	NM:i:0	RG:Z:one
      """
    And the BAM header of "out/one.bam" contains "@HD	VN:1.6	SO:coordinate"
    And the BAM header of "out/one.bam" contains "@SQ	SN:chr1	LN:3000"
    And the BAM header of "out/one.bam" contains "@RG	ID:one	SM:one"
    And the records of "out/removed.sam" are:
      """
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	MD:Z:4C3	NM:i:1	RG:Z:p
      """
    And the records of "out/unassigned.sam" are:
      """
      u	0	chr1	41	60	8M	*	0	0	AAATAGTA	IIIIIIII	MD:Z:8	NM:i:0	RG:Z:p
      """
    And the file "out/removed.sam" contains "@HD	VN:1.6	SO:coordinate"
    And the file "out/unassigned.sam" contains "@SQ	SN:chr1	LN:3000"

  Scenario: A FASTQ output of an aligned input holds its reads as sequenced
    When I run `unmux aligned.sam --out out.fq`
    Then the exit code is 0
    And the file "out.fq" is:
      """
      @f RG:Z:x
      TTTCCTCA
      +
      ABCDEFGH
      @r RG:Z:x
      ATGCTTTT
      +
      HGFEDCBA
      @u RG:Z:x
      AAATAGTA
      +
      IIIIIIII
      """

  Scenario: Records that a template builds are unmapped beside the kept records of a bin that shares their file
    When I run `unmux aligned.sam --pool p --group bc={one=TTTC} --group bc::loc=0:0:4 --sample one=bc::one --extract r=0:4:end --template r --out out.sam --unassigned out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      f	4	*	0	0	*	*	0	0	CTCA	EFGH	RG:Z:one
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	MD:Z:4C3	NM:i:1	RG:Z:p
      u	0	chr1	41	60	8M	*	0	0	AAATAGTA	IIIIIIII	MD:Z:8	NM:i:0	RG:Z:p
      """
    # A built record breaks the input's coordinate sort, so the file is unsorted but grouped by name.
    And the file "out.sam" contains "@HD	VN:1.6	SO:unsorted	GO:query"
    And the file "out.sam" contains "@SQ	SN:chr1	LN:3000"
    And the file "out.sam" contains "@PG	ID:bwa	PN:bwa	VN:0.7.17"
    And the file "out.sam" contains "@RG	ID:one	SM:one"
    And the file "out.sam" contains "@RG	ID:p	SM:p	LB:p"

  Scenario: A --tag joins the tags of a kept record, and one whose stream is absent drops the record's own copy
    Given a file "tagged.sam" containing:
      """
      @HD	VN:1.6	SO:coordinate
      @SQ	SN:chr1	LN:3000
      f	0	chr1	1	60	8M	*	0	0	TTTCCTCA	ABCDEFGH	CB:Z:old	CY:Z:IIII	NM:i:0
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	CB:Z:old	CY:Z:IIII	NM:i:1
      """
    When I run `unmux tagged.sam --pool p --group bc={a=TTTC} --group bc::loc=0:0:4 --extract s=@bc --extract u=0:4:8 --tag CB=s --tag RX=u --out out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      f	0	chr1	1	60	8M	*	0	0	TTTCCTCA	ABCDEFGH	CB:Z:TTTC	CY:Z:ABCD	NM:i:0	RX:Z:CTCA	QX:Z:EFGH	RG:Z:p
      r	16	chr1	17	37	8M	*	0	0	AAAAGCAT	ABCDEFGH	NM:i:1	RX:Z:TTTT	QX:Z:DCBA	RG:Z:p
      """

  Scenario: A --tag or --qc-tag that would replace an alignment tag of a kept record is refused
    When I run `unmux aligned.sam --pool p --extract u=0:0:4 --tag NM=u --out out.sam`
    Then the exit code is 1
    And stderr contains "--tag/--qc-tag `NM` would overwrite an alignment tag of records that keep their alignment; choose another tag"
    When I run `unmux aligned.sam --pool p --qc-tag=XS --out out.sam`
    Then the exit code is 1
    And stderr contains "--tag/--qc-tag `XS` would overwrite an alignment tag of records that keep their alignment"
    # A record that a template builds has no alignment tags to replace.
    When I run `unmux aligned.sam --pool p --extract u=0:0:4 --template u --tag NM=u --out out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      f	4	*	0	0	*	*	0	0	TTTC	ABCD	RG:Z:p	NM:Z:TTTC
      r	4	*	0	0	*	*	0	0	ATGC	HGFE	RG:Z:p	NM:Z:ATGC
      u	4	*	0	0	*	*	0	0	AAAT	IIII	RG:Z:p	NM:Z:AAAT
      """

  Scenario: Under --per-record, a coordinate-sorted pair keeps its alignments and its sort order
    Given a file "coord.sam" containing:
      """
      @HD	VN:1.6	SO:coordinate
      @SQ	SN:chr1	LN:3000
      q1	99	chr1	100	60	8M	=	300	208	ACGTACGT	ABCDEFGH
      q2	99	chr1	200	60	8M	=	400	208	ACGTACGT	ABCDEFGH
      q1	147	chr1	300	60	8M	=	100	-208	GGGGTTTT	HGFEDCBA
      q2	147	chr1	400	60	8M	=	200	-208	GGGGTTTT	HGFEDCBA
      """
    When I run `unmux coord.sam --pool p --out out.sam`
    Then the exit code is 1
    And stderr contains "paired record `q1` is followed by `q2`, not its mate"
    When I run `unmux coord.sam --pool p --per-record --out out.sam`
    Then the exit code is 0
    And the records of "out.sam" are:
      """
      q1	99	chr1	100	60	8M	=	300	208	ACGTACGT	ABCDEFGH	RG:Z:p
      q2	99	chr1	200	60	8M	=	400	208	ACGTACGT	ABCDEFGH	RG:Z:p
      q1	147	chr1	300	60	8M	=	100	-208	GGGGTTTT	HGFEDCBA	RG:Z:p
      q2	147	chr1	400	60	8M	=	200	-208	GGGGTTTT	HGFEDCBA	RG:Z:p
      """
    And the file "out.sam" contains "@HD	VN:1.6	SO:coordinate"

  Scenario: Records of an aligned input zipped with another input are written unmapped, to CRAM too, with a warning
    Given a file "index.fq" containing:
      """
      @f
      ACGTACGT
      +
      IIIIIIII
      @r
      ACGTACGT
      +
      IIIIIIII
      @u
      ACGTACGT
      +
      IIIIIIII
      """
    When I run `unmux aligned.sam index.fq --pool p --out out.sam`
    Then the exit code is 0
    And stderr contains "input file 0 (aligned.sam) is aligned (@SQ present), but records from several inputs are written unmapped; give it alone to keep its alignments"
    And the records of "out.sam" are:
      """
      f	77	*	0	0	*	*	0	0	TTTCCTCA	ABCDEFGH	RG:Z:p
      f	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      r	77	*	0	0	*	*	0	0	ATGCTTTT	HGFEDCBA	RG:Z:p
      r	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      u	77	*	0	0	*	*	0	0	AAATAGTA	IIIIIIII	RG:Z:p
      u	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      """
    When I run `unmux aligned.sam index.fq --pool p --out out.cram`
    Then the exit code is 0
    And stderr contains "input file 0 (aligned.sam) is aligned (@SQ present), but records from several inputs are written unmapped"
    When I run `unmux out.cram --pool p --out back.sam`
    Then the exit code is 0
    And the records of "back.sam" are:
      """
      f	77	*	0	0	*	*	0	0	TTTCCTCA	ABCDEFGH	RG:Z:p
      f	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      r	77	*	0	0	*	*	0	0	ATGCTTTT	HGFEDCBA	RG:Z:p
      r	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      u	77	*	0	0	*	*	0	0	AAATAGTA	IIIIIIII	RG:Z:p
      u	141	*	0	0	*	*	0	0	ACGTACGT	IIIIIIII	RG:Z:p
      """
