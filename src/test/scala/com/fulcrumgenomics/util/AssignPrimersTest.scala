/*
 * The MIT License
 *
 * Copyright (c) 2020 Fulcrum Genomics
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 *
 */

package com.fulcrumgenomics.util

import com.fulcrumgenomics.bam.api.{SamRecord, SamWriter}
import com.fulcrumgenomics.testing.SamBuilder.{Minus, Plus}
import com.fulcrumgenomics.testing.{DovetailPairs, SamBuilder, UnitSpec}
import htsjdk.samtools.SamPairUtil
import org.scalatest.OptionValues

class AssignPrimersTest extends UnitSpec with OptionValues {
  private def checkMatch(rec: SamRecord, amplicon: Option[Amplicon] = None, mateAmplicon: Option[Amplicon] = None) = {
    amplicon match {
      case None =>
        rec.contains(AssignPrimers.PrimerCoordinateTag) shouldBe false
        rec.contains(AssignPrimers.AmpliconIdentifierTag) shouldBe false
      case Some(amp) =>
        if (rec.positiveStrand) {
          rec.get[String](AssignPrimers.PrimerCoordinateTag).value shouldBe amp.leftPrimerLocation
        }
        else {
          rec.get[String](AssignPrimers.PrimerCoordinateTag).value shouldBe amp.rightPrimerLocation
        }
        rec.get[String](AssignPrimers.AmpliconIdentifierTag).value shouldBe amp.identifier
    }

    mateAmplicon match {
      case None =>
        rec.contains(AssignPrimers.MatePrimerCoordinateTag) shouldBe false
        rec.contains(AssignPrimers.MateAmpliconIdentifierTag) shouldBe false
      case Some(amp) =>
        rec.paired shouldBe true
        if (rec.matePositiveStrand) {
          rec.get[String](AssignPrimers.MatePrimerCoordinateTag).value shouldBe amp.leftPrimerLocation
        }
        else {
          rec.get[String](AssignPrimers.MatePrimerCoordinateTag).value shouldBe amp.rightPrimerLocation
        }
        if (amplicon.contains(amp)) { // same amplicon
          rec.get[String](AssignPrimers.MateAmpliconIdentifierTag).value shouldBe "="
        }
        else {
          rec.get[String](AssignPrimers.MateAmpliconIdentifierTag).value shouldBe amp.identifier
        }
    }
  }
  private def checkMatch(rec: SamRecord, amplicon: Amplicon): Unit = {
    val _ = checkMatch(rec=rec, amplicon=Some(amplicon))
  }
  private def checkMatch(rec: SamRecord, amplicon: Amplicon, mateAmplicon: Amplicon): Unit = {
    val _ = checkMatch(rec=rec, amplicon=Some(amplicon), mateAmplicon=Some(mateAmplicon))
  }

  {
    val ampliconsPath = makeTempFile("amplicons.", ".txt")
    val outputBam     = makeTempFile("output.", ".bam")
    val metricsPath   = makeTempFile("metrics.", ".txt")

    // The amplicons to match against
    val amplicons = Seq(
      Amplicon("chr1", 100, 120, 180, 200),
      Amplicon("chr1", 500, 520, 580, 600),
      Amplicon("chr5", 100, 120, 180, 200)
    )

    // The reads to assign
    val builder = new SamBuilder()
    builder.addFrag(start=100, cigar="100M") // matches amplicon #1
    builder.addFrag(start=100, cigar="50S50M", strand=SamBuilder.Minus) // no match, wrong strand
    builder.addPair(start1=500, cigar1="100M", start2=501, cigar2="100M") // match amplicon #2 R1->F, R2->R
    builder.addPair(start1=501, cigar1="100M", strand1=SamBuilder.Minus, start2=500, cigar2="100M", strand2=SamBuilder.Plus) // match amplicon #2 R1->R, R2->F
    builder.addPair(start1=100, start2=501) // match amplicon #1 and #2, R1->1F, R2->2R
    builder.addPair(start1=100, start2=10000) // match amplicon #1 for R1->1F, no match for R2
    builder.addPair(contig=4, start1=100, start2=101) // match amplicon #5 , R1->F, R2->R
    // Reads to test --annotate-all, where we have a primary and supplementary read
    // R1->1F, R2_primary->2R, R2_supplementary->NA.  If --annotate-all is used, then R2_supplementary should have 2R
    val Seq(matePrimary, _) = builder.addPair(start1=100, start2=551, cigar1="100M", cigar2="50S50M")
    builder.addFrag(name=matePrimary.name, contig=2, start=1, cigar="50M50S", strand=Minus).foreach { supplemental =>
      supplemental.paired        = true
      supplemental.firstOfPair   = false
      supplemental.secondOfPair  = true
      supplemental.supplementary = true
      SamPairUtil.setMateInformationOnSupplementalAlignment(supplemental.asSam, matePrimary.asSam, true)
    }

    Metric.write(ampliconsPath, amplicons)

    // Test with/without --annotate-all set
    Seq(false, true).foreach { annotateAll =>
      val label = if (annotateAll) " with --annotate-all" else ""
      "AssignPrimers" should s"assign primers to reads$label" in {
        val tool = new AssignPrimers(
          input       = builder.toTempFile(),
          primers     = ampliconsPath,
          output      = outputBam,
          metrics     = metricsPath,
          annotateAll = annotateAll
        )

        tool.execute()

        // check the output BAM
        val outputRecs = readBamRecs(bam=outputBam)
        // The output BAM may be resorted, so the following methods retrieve records by read name (since they're numerically indexed)
        def recs(nameIndex: Int): Seq[SamRecord] = outputRecs.filter(_.name.toInt == nameIndex)
        def rec(nameIndex: Int): SamRecord = recs(nameIndex) match {
          case Seq(rec) => rec
          case records  => throw new IllegalStateException(s"Found ${records.length}")
        }

        // frag
        checkMatch(rec=rec(0), amplicons(0))
        // frag
        checkMatch(rec=rec(1))
        // pair #1
        checkMatch(rec=recs(2).head, amplicons(1), amplicons(1))
        checkMatch(rec=recs(2).last, amplicons(1), amplicons(1))
        // pair #2
        checkMatch(rec=recs(3).head, amplicons(1), amplicons(1))
        checkMatch(rec=recs(3).last, amplicons(1), amplicons(1))
        // pair #3
        checkMatch(rec=recs(4).head, amplicons(0), amplicons(1))
        checkMatch(rec=recs(4).last, amplicons(1), amplicons(0))
        // pair #4
        checkMatch(rec=recs(5).head, amplicons(0))
        checkMatch(rec=recs(5).last, None, Some(amplicons(0)))
        // pair #5
        checkMatch(rec=recs(6).head, amplicons(2), amplicons(2))
        checkMatch(rec=recs(6).last, amplicons(2), amplicons(2))
        // pair #6
        checkMatch(rec=recs(7).head, amplicons(0), amplicons(1))
        checkMatch(rec=recs(7)(1), amplicons(1), amplicons(0))
        if (annotateAll) { // the amplicon tag (ma) **is** set in this case
          checkMatch(rec=recs(7)(2), amplicons(1), amplicons(0))
        } else { // the amplicon tag (ma) **is not** set in this case
          checkMatch(rec=recs(7)(2), None, Some(amplicons(0)))
        }

        // check the metrics
        val metrics       = Metric.read[AssignPrimersMetric](metricsPath)
        val allIdentifier = AssignPrimersMetric.AllAmpliconsIdentifier
        val expected      = IndexedSeq(
          AssignPrimersMetric(identifier=amplicons(0).identifier, left=4, right=0, r1s=4, r2s=0, pairs=0),
          AssignPrimersMetric(identifier=amplicons(1).identifier, left=2, right=4, r1s=2, r2s=4, pairs=2),
          AssignPrimersMetric(identifier=amplicons(2).identifier, left=1, right=1, r1s=1, r2s=1, pairs=1),
          AssignPrimersMetric(identifier=allIdentifier,           left=7, right=5, r1s=7, r2s=5, pairs=3)
        ).map(_.finalize(total=outputRecs.length.toLong))

        metrics.length shouldBe amplicons.length + 1
        metrics.zip(expected).foreach { case (act, exp) =>
          // compare one-by-one to make it easier to debug
          act.finalize(0) shouldBe exp.finalize(0)  // just the values
          act shouldBe exp // now the fractions
        }
        metrics.length shouldBe expected.length

      }
    }
  }

  Seq(false, true).foreach { r1NegativeStrand =>
    val strand = if (r1NegativeStrand) "negative" else "positive"
    "AssignPrimers" should s"annotate a dovetail FR pair without MC tags with --annotate-all and R1 on the $strand strand" in {
      val (forward, reverse) = DovetailPairs.pair(withMateCigar=false)
      val reads = if (r1NegativeStrand) IndexedSeq(reverse, forward) else IndexedSeq(forward, reverse)
      reads.zipWithIndex.foreach { case (rec, index) =>
        rec.firstOfPair  = index == 0
        rec.secondOfPair = index == 1
        rec.contains("MC") shouldBe false
        rec.insertSize shouldBe 0
      }

      val inputBam      = makeTempFile("input.", ".bam")
      val outputBam     = makeTempFile("output.", ".bam")
      val ampliconsPath = makeTempFile("amplicons.", ".txt")
      val metricsPath   = makeTempFile("metrics.", ".txt")
      val amplicon      = Amplicon("chr1", 28, 32, 140, 149)
      val writer        = SamWriter(inputBam, reads.head.header)
      writer ++= reads
      writer.close()
      Metric.write(ampliconsPath, IndexedSeq(amplicon))

      new AssignPrimers(
        input       = inputBam,
        primers     = ampliconsPath,
        output      = outputBam,
        metrics     = metricsPath,
        annotateAll = true
      ).execute()

      val expectedMetrics = IndexedSeq(amplicon.identifier, AssignPrimersMetric.AllAmpliconsIdentifier).map { identifier =>
        AssignPrimersMetric(identifier=identifier, left=1, right=1, r1s=1, r2s=1, pairs=1).finalize(total=2)
      }
      Metric.read[AssignPrimersMetric](metricsPath) shouldBe expectedMetrics

      val outputRecs = readBamRecs(outputBam)
      outputRecs should have length 2
      reads.foreach { input =>
        val output = outputRecs.find(_.firstOfPair == input.firstOfPair).value
        output.name shouldBe input.name
        output.flags shouldBe input.flags
        output.start shouldBe input.start
        output.cigar shouldBe input.cigar
        output.basesString shouldBe input.basesString
        output.contains("MC") shouldBe false
        output.insertSize shouldBe 0
        checkMatch(rec=output, amplicon=amplicon, mateAmplicon=amplicon)
      }
    }
  }

  Seq(false, true).foreach { annotateAll =>
    it should s"not assign a missing primer with annotateAll=$annotateAll" in {
      val amplicon      = Amplicon("chr1", -1, -1, 180, 200)
      val ampliconsPath = makeTempFile("amplicons.", ".txt")
      val outputBam     = makeTempFile("output.", ".bam")
      val metricsPath   = makeTempFile("metrics.", ".txt")
      Metric.write(ampliconsPath, Seq(Amplicon("chr1", -1, -1, 1, 30), amplicon))

      // The start of R1 is within the slop of -1, the coordinate of the missing left primers, while R2 matches a primer
      val builder = new SamBuilder()
      builder.addPair(start1=3, start2=101)
      new AssignPrimers(input=builder.toTempFile(), primers=ampliconsPath, output=outputBam, metrics=metricsPath, annotateAll=annotateAll).execute()

      val recs = readBamRecs(outputBam)
      recs should have size 2
      checkMatch(rec=recs.find(_.firstOfPair).value, amplicon=None, mateAmplicon=Some(amplicon))
      checkMatch(rec=recs.find(_.secondOfPair).value, amplicon=Some(amplicon), mateAmplicon=None)
      Metric.read[AssignPrimersMetric](metricsPath) shouldBe Seq(
        AssignPrimersMetric(identifier="chr1:-1-30"),
        AssignPrimersMetric(identifier="chr1:-1-200",  right=1, r2s=1),
        AssignPrimersMetric(identifier="AllAmplicons", right=1, r2s=1),
      ).map(_.finalize(total=2))
    }
  }

  {
    // The expected tags are given literally, since a missing primer means they don't follow from the strand of the read
    val leftOnly   = Amplicon("chr1", 100, 120, -1, -1)
    val rightOnly  = Amplicon("chr1", -1, -1, 180, 200)
    val both       = Amplicon("chr1", 100, 120, 180, 200)
    val leftRead   = Map("rp" -> "chr1:100-120", "ra" -> "chr1:100--1")
    val leftMate   = Map("mp" -> "chr1:100-120", "ma" -> "chr1:100--1")
    val rightRead  = Map("rp" -> "chr1:180-200", "ra" -> "chr1:-1-200")
    val rightMate  = Map("mp" -> "chr1:180-200", "ma" -> "chr1:-1-200")

    // Each row has the start and strand of the R1 primary, R1 supplementary, and R2 primary (100bp each), then their tags
    Seq(
      ("a left-only amplicon to a reverse supplementary when the primary matches",
        leftOnly,  (100, Plus),   (5000, Minus), (300, Minus),
        leftRead, leftRead, leftMate, AssignPrimersMetric("", left=1, r1s=1)),
      ("a right-only amplicon to a forward supplementary when the primary matches",
        rightOnly, (101, Minus),  (5000, Plus),  (20, Plus),
        rightRead, rightRead, rightMate, AssignPrimersMetric("", right=1, r1s=1)),
      ("a left-only amplicon to a reverse primary when the supplementary matches",
        leftOnly,  (5000, Minus), (100, Plus),   (4800, Plus),
        leftRead, leftRead, leftMate, AssignPrimersMetric("", left=1, r1s=1)),
      ("a right-only amplicon to a forward primary when the supplementary matches",
        rightOnly, (5000, Plus),  (101, Minus),  (5200, Minus),
        rightRead, rightRead, rightMate, AssignPrimersMetric("", right=1, r1s=1)),
      ("a left-only amplicon to both ends of an FR pair without calling it a primer pair",
        leftOnly,  (151, Minus),  (100, Plus),   (100, Plus),
        leftRead ++ leftMate, leftRead ++ leftMate, leftRead ++ leftMate, AssignPrimersMetric("", left=2, r1s=1, r2s=1)),
      ("a right-only amplicon to both ends of an FR pair without calling it a primer pair",
        rightOnly, (50, Plus),    (101, Minus),  (101, Minus),
        rightRead ++ rightMate, rightRead ++ rightMate, rightRead ++ rightMate, AssignPrimersMetric("", right=2, r1s=1, r2s=1)),
      ("a two-primer amplicon when split alignments of a read match both of its primers",
        both,      (100, Plus),   (101, Minus),  (101, Minus),
        Map("rp" -> "chr1:100-120", "ra" -> "chr1:100-200", "mp" -> "chr1:180-200", "ma" -> "="),
        Map("rp" -> "chr1:180-200", "ra" -> "chr1:100-200", "mp" -> "chr1:180-200", "ma" -> "chr1:100-200"),
        Map("rp" -> "chr1:180-200", "ra" -> "chr1:100-200", "mp" -> "chr1:100-120", "ma" -> "="),
        AssignPrimersMetric("", left=1, right=1, r1s=1, r2s=1, pairs=1)),
    ).foreach { case (description, amplicon, (start1, strand1), (startSupp, strandSupp), (start2, strand2), tags1, tagsSupp, tags2, metric) =>
      it should s"with --annotate-all assign $description" in {
        val builder     = new SamBuilder()
        val Seq(r1, r2) = builder.addPair(start1=start1, strand1=strand1, start2=start2, strand2=strand2)
        builder.addFrag(name=r1.name, start=startSupp, strand=strandSupp).foreach { supplementary =>
          supplementary.paired        = true
          supplementary.firstOfPair   = true
          supplementary.supplementary = true
          SamPairUtil.setMateInformationOnSupplementalAlignment(supplementary.asSam, r2.asSam, true)
        }

        builder.addFrag(start=20000) // no match, for a total of four reads so that the fractions in the metrics are exact

        val ampliconsPath = makeTempFile("amplicons.", ".txt")
        val outputBam     = makeTempFile("output.", ".bam")
        val metricsPath   = makeTempFile("metrics.", ".txt")
        Metric.write(ampliconsPath, Seq(amplicon))
        new AssignPrimers(input=builder.toTempFile(), primers=ampliconsPath, output=outputBam, metrics=metricsPath, annotateAll=true).execute()

        val recs = readBamRecs(outputBam)
        recs should have size 4
        def tags(rec: SamRecord): Map[String, String] = AssignPrimers.tags.flatMap(tag => rec.get[String](tag).map(tag -> _)).toMap
        val (paired, unpaired) = recs.partition(_.paired)
        tags(paired.find(rec => rec.firstOfPair && !rec.supplementary).value) shouldBe tags1
        tags(paired.find(rec => rec.firstOfPair && rec.supplementary).value) shouldBe tagsSupp
        tags(paired.find(_.secondOfPair).value) shouldBe tags2
        unpaired.map(tags) shouldBe Seq(Map.empty)
        Metric.read[AssignPrimersMetric](metricsPath) shouldBe Seq(amplicon.identifier, "AllAmplicons").map { identifier =>
          metric.copy(identifier=identifier).finalize(total=4)
        }
      }
    }
  }
}
