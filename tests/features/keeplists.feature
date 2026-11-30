Feature: A keeplist of plain tags costs about the same per read whatever its size
  A cell barcode keeplist holds hundreds of thousands of plain ACGT tags of one length. With no
  indel budget, a tag can match a read only where it is within the substitution budget of the
  read's bases, so unmux searches only the tags near the bases of each window. With one, a tag can
  match a read only where a block of its bases that no indel falls in lies near the read's bases,
  so unmux searches only the tags with such a block there. Either way it assigns each read exactly
  as a search of every tag would.

  Scenario: 10,000 reads against a keeplist of 100,000 tags are assigned within a minute
    # Read i is tag i with one base changed, so 9,985 reads are one substitution from their tag
    # alone; the other 15 are one substitution from two tags, which mode=nearest leaves unassigned.
    Given a tag file "cells.tsv" of 100000 distinct random 16 bp tags
    And a file "reads.fq" of 10000 reads, each a tag of "cells.tsv" with one base changed
    When I run `unmux reads.fq --group cb=cells.tsv --group cb::loc=0:0:16,dist=1,mode=nearest --extract cell=@cb --tag CB=cell --sample one=cb --out out.sam --unassigned un.sam --qc-tag --metrics-summary summary.tsv --threads 1` allowing 60 seconds
    Then the run finished in the time allowed
    And the exit code is 0
    And the file "summary.tsv" contains "0.998500"
    And the file "out.sam" contains "CB:Z:ATGGCCACGAATTTAC"
    And the file "out.sam" contains ""tag":"ATGGCCACGAATTTAC","loc":"0:0:16","obs":"CTGGCCACGAATTTAC","sub":1,"ind":0"

  Scenario Outline: 10,000 reads with an indel against a keeplist of 100,000 tags are assigned within a minute
    # Read i is tag i with a base deleted or inserted at base i of 16, so most reads are one indel
    # from their tag; the rest are as near another tag, which mode=nearest leaves unassigned.
    Given a tag file "cells.tsv" of 100000 distinct random 16 bp tags
    And a file "reads.fq" of 10000 reads, each a tag of "cells.tsv" with one base <edit>
    When I run `unmux reads.fq --group cb=cells.tsv --group cb::loc=0:0:17,dist=1:1,mode=nearest --extract cell=@cb --tag CB=cell --sample one=cb --out out.sam --unassigned un.sam --qc-tag --metrics-summary summary.tsv --threads 1` allowing 60 seconds
    Then the run finished in the time allowed
    And the exit code is 0
    And the file "summary.tsv" contains "<assigned>"
    And the file "out.sam" contains "<slug>"

    Examples:
      | edit     | assigned | slug                                                                                |
      | deleted  | 0.999200 | "tag":"ATGGCCACGAATTTAC","loc":"0:0:15","obs":"TGGCCACGAATTTAC","sub":0,"ind":1     |
      | inserted | 0.994800 | "tag":"ATTGTCCGTCTCAATT","loc":"0:0:17","obs":"ATTGATCCGTCTCAATT","sub":0,"ind":1   |
