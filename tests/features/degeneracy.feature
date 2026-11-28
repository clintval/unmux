Feature: The sequences that ambiguity codes add to a group are warned about and capped
  An ambiguity code in a tag stands for two to four bases, so a tag that holds some matches many
  concrete sequences. Across a group, unmux counts the sequences that ambiguity codes add past one
  per tag: past 100,000 it warns and past 10,000,000 it refuses the group, giving the count. Plain
  ACGT tags add none, so a keeplist of plain barcodes draws neither, however many tags it holds.

  Background:
    Given a file "reads.fq" containing:
      """
      @r1
      ACGTATGGCCCCTTTT
      +
      IIIIIIIIIIIIIIII
      """

  Scenario: a keeplist of more than 100,000 plain tags draws no degeneracy warning
    Given a tag file "cells.tsv" of 100001 distinct random 16 bp tags
    When I run `unmux reads.fq --group cb=cells.tsv --group cb::loc=0:0:16 --extract cell=@cb --tag CB=cell --out out.sam`
    Then the exit code is 0
    And stderr does not contain "consider tightening the degenerate positions"

  Scenario: ambiguity codes that add more than 100,000 sequences are warned about with their count
    # Each tag expands to 4^8 = 65,536 sequences, so the two add 131,070 past one per tag.
    When I run `unmux reads.fq --group bc={a=NNNNNNNNA,b=NNNNNNNNC} --group bc::loc=0:0:9 --sample-from-group bc --out %sample.fq --unassigned un.fq`
    Then the exit code is 0
    And stderr contains "group `bc`: ambiguity codes add 131070 sequences to its 2 tags (consider tightening the degenerate positions)"

  Scenario: ambiguity codes that add more than 10,000,000 sequences are refused with their count
    # Each tag expands to 4^10 = 1,048,576 sequences, so the ten add 10,485,750 past one per tag.
    When I run `unmux reads.fq --group bc={a=AANNNNNNNNNN,b=ACNNNNNNNNNN,c=AGNNNNNNNNNN,d=ATNNNNNNNNNN,e=CANNNNNNNNNN,f=CCNNNNNNNNNN,g=CGNNNNNNNNNN,h=CTNNNNNNNNNN,i=GANNNNNNNNNN,j=GCNNNNNNNNNN} --sample-from-group bc --out %sample.fq --unassigned un.fq`
    Then the exit code is 1
    And stderr contains "group `bc`: ambiguity codes add 10485750 sequences to its 10 tags, over the 10000000 cap"
