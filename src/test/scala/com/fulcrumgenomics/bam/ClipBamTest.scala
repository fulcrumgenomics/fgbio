/*
 * The MIT License
 *
 * Copyright (c) 2017 Fulcrum Genomics LLC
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
 */

package com.fulcrumgenomics.bam

import com.fulcrumgenomics.FgBioDef.unreachable
import com.fulcrumgenomics.bam.ClippingMode.{Hard, Soft, SoftWithMask}
import com.fulcrumgenomics.bam.api.SamOrder.Queryname
import com.fulcrumgenomics.bam.api.SamRecord.UnmappedStart
import com.fulcrumgenomics.bam.api.{SamRecord, SamSource}
import com.fulcrumgenomics.testing.SamBuilder._
import com.fulcrumgenomics.testing.{DovetailPairs, ErrorLogLevel, ReferenceSetBuilder, SamBuilder, UnitSpec}
import com.fulcrumgenomics.util.Metric
import htsjdk.samtools.SAMTag
import htsjdk.samtools.reference.ReferenceSequenceFileFactory
import htsjdk.samtools.util.SequenceUtil
import org.scalatest.OptionValues

import scala.util.Random

class ClipBamTest extends UnitSpec with ErrorLogLevel with OptionValues {
  private val ref = {
    val builder = new ReferenceSetBuilder
    builder.add("chr1").add("AAAAAAAAAA", 500) // 5000 bases
    builder.add("chr2").add("CCCCCCCCCC", 500) // 5000 bases
    builder.toTempFile()
  }

  private val dummyBam = makeTempFile("dummy.", ".bam")

  private object StartAndEnd {
    def apply(r: SamRecord): StartAndEnd = StartAndEnd(start=r.start, end=r.end)
  }

  private case class StartAndEnd(start: Int, end: Int) {
    // NB: assumes FR reads
    private[bam] def checkClipping(r: SamRecord, fivePrime: Int, threePrime: Int) = {
      if (r.negativeStrand) {
        r.start shouldBe (this.start + threePrime)
        r.end shouldBe (this.end - fivePrime)
      }
      else {
        r.start shouldBe (this.start + fivePrime)
        r.end shouldBe (this.end - threePrime)
      }
    }
  }

  private case class StartsAndEnds(r1: SamRecord, r2: SamRecord) {
    private val prior1 = StartAndEnd(r1)
    private val prior2 = StartAndEnd(r2)
    // NB: assumes FR reads
    private[bam] def checkClipping(r1: SamRecord, r2: SamRecord,
                      readOneFivePrime: Int, readOneThreePrime: Int,
                      readTwoFivePrime: Int, readTwoThreePrime: Int) = {
      prior1.checkClipping(r=r1, readOneFivePrime, readOneThreePrime)
      prior2.checkClipping(r=r2, readTwoFivePrime, readTwoThreePrime)
    }
  }

  "ClipBam.clip" should "should fail when no clipping options are given" in {
    an[Exception] should be thrownBy new ClipBam(input=dummyBam, output=dummyBam, ref=ref)
  }

  it should "not clip reads where either read is unaligned" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=100, unmapped2=true)
    val expected = r1.cigar
    clipper.clipPair(r1, r2)
    r1.cigar shouldBe expected
  }

  it should "not clip reads that are on different chromosomes" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=100)
    r2.refIndex = 1
    r1.mateRefIndex = 1

    val (r1Exp, r2Exp) = (r1.cigar, r2.cigar)
    clipper.clipPair(r1, r2)
    r1.cigar shouldBe r1Exp
    r2.cigar shouldBe r2Exp
  }

  it should "not clip reads that are abutting but not overlapped" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=150)

    val (r1Exp, r2Exp) = (r1.cigar, r2.cigar)
    clipper.clipPair(r1, r2)
    r1.cigar shouldBe r1Exp
    r2.cigar shouldBe r2Exp
  }

  it should "not clip non-FR reads " in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=100, strand2=Plus)

    val (r1Exp, r2Exp) = (r1.cigar, r2.cigar)
    clipper.clipPair(r1, r2)
    r1.cigar shouldBe r1Exp
    r2.cigar shouldBe r2Exp
  }

  it should "clip reads that are fully overlapped" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=100)

    clipper.clipPair(r1, r2)
    r1.cigar.toString shouldBe "25M25H"
    r2.cigar.toString shouldBe "25H25M"
  }

  it should "clip reads that are overlapped by just one base" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=149)

    r1.end shouldBe r2.start
    clipper.clipPair(r1, r2)
    r1.end shouldBe (r2.start - 1)
  }

  it should "handle reads that contain insertions" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=130, cigar1="40M2I8M", cigar2="10M2I38M")

    r1.end >= r2.start shouldBe true
    clipper.clipPair(r1, r2)
    r1.end >= r2.start shouldBe false
  }

  it should "handle reads that contain deletions" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=130, cigar1="40M2D10M", cigar2="10M2D40M")

    r1.end >= r2.start shouldBe true
    clipper.clipPair(r1, r2)
    r1.end >= r2.start shouldBe false
  }

  it should "clip a fixed amount on the ends of the reads with reads that do not overlap" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref,
      readOneFivePrime=1, readOneThreePrime=2, readTwoFivePrime=3, readTwoThreePrime=4)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=150)

    val prior = StartsAndEnds(r1, r2)
    r1.end shouldBe (r2.start - 1)
    clipper.clipPair(r1, r2)
    prior.checkClipping(r1, r2, 1, 2, 3, 4)
  }

  it should "clip a fixed amount on the ends of the reads with reads with clipping present" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref,
      readOneFivePrime=5, readOneThreePrime=2, readTwoFivePrime=3, readTwoThreePrime=4)
    val Seq(r1, r2) = builder.addPair(start1=104, start2=150)

    r1.cigar = "4H46M"
    r2.cigar = "44M6H"

    val prior = StartsAndEnds(r1, r2)
    r1.end shouldBe (r2.start - 1)
    clipper.clipPair(r1, r2)
    // R1 5' end has one more base clipped
    // R1 3' end has two bases clipped
    // R2 5' end has has no more bases clipped
    // R2 e' end has four bases clipped
    prior.checkClipping(r1, r2, 1, 2, 0, 4)
  }

  it should "clip a fixed amount on the ends of the reads then clip overlapping reads" in {
    val builder = new SamBuilder(readLength=50)
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref,
      readOneFivePrime=0, readOneThreePrime=1, readTwoFivePrime=0, readTwoThreePrime=1, clipOverlappingReads=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=146)

    val prior = StartsAndEnds(r1, r2)
    r1.end shouldBe (r2.start + 3) // four bases overlap!
    clipper.clipPair(r1, r2)
    r1.end shouldBe (r2.start - 1)
    prior.checkClipping(r1, r2, 0, 2, 0, 2) // clipping due to overlapping reads
  }

  Seq(Plus, Minus).foreach { strand1 =>
    Seq(Plus, Minus).foreach { strand2 =>
      it should s"clip a fixed amount on the ends of the reads in $strand1/$strand2" in {
        val builder = new SamBuilder(readLength=50)
        val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref,
          readOneFivePrime=1, readOneThreePrime=2, readTwoFivePrime=3, readTwoThreePrime=4)
        val Seq(r1, r2) = builder.addPair(start1=100, start2=150, strand1=strand1, strand2=strand2)

        val prior = StartsAndEnds(r1, r2)
        r1.end shouldBe (r2.start - 1)
        clipper.clipPair(r1, r2)
        prior.checkClipping(r1, r2, 1, 2, 3, 4)
      }
    }
  }

  Seq(false, true).foreach { clipBasesPastMate =>
    it should s"unmap the reverse read of a pair with coincident 5' ends when clipping overlapping reads (clipBasesPastMate=$clipBasesPastMate)" in {
      // R1 is +/50-149 and R2 is -/1-50, so both 5' ends are at 50 and the reads overlap by one base
      val builder = new SamBuilder(readLength=100, sort=Some(Queryname))
      builder.addPair(name="q1", start1=50, cigar1="100M", strand1=Plus, start2=1, cigar2="50S50M", strand2=Minus)

      val out        = makeTempFile("out.", ".bam")
      val metricsOut = makeTempFile("out.", ".txt")
      new ClipBam(
        input=builder.toTempFile(), output=out, metrics=Some(metricsOut), ref=ref,
        clipOverlappingReads=true, clipBasesPastMate=clipBasesPastMate
      ).execute()

      val Seq(r1, r2) = SamSource(out).toSeq.sortBy(r => if (r.firstOfPair) 1 else 2)
      r1.mapped shouldBe true
      r1.start shouldBe 50
      r1.end shouldBe 50
      r1.mateUnmapped shouldBe true
      r2.unmapped shouldBe true
      r2.mateStart shouldBe r1.start

      val metrics = Metric.read[ClippingMetrics](metricsOut)
      metrics.find(_.read_type == ReadType.ReadOne).value.bases_clipped_overlapping shouldBe 99
      metrics.find(_.read_type == ReadType.ReadTwo).value.reads_unmapped shouldBe 1
    }
  }

  Seq(true, false).foreach { forwardIsR1 =>
    it should s"clip bases past the mate the same regardless of which read is R1 (forwardIsR1=$forwardIsR1)" in {
      // The forward read is 158-217 and the reverse read is 116-175.  After the fixed clipping the forward read is
      // aligned at 185-210 and the reverse read at 120-173, so every aligned base of the forward read lies past the
      // reverse read's end, while the reverse read extends before the forward read's start of 158.  Both reads must be
      // judged against their mate's boundaries before either is clipped.
      val builder = new SamBuilder(readLength=60)
      val Seq(r1, r2) = {
        if (forwardIsR1) builder.addPair(start1=158, start2=116, strand1=Plus, strand2=Minus)
        else builder.addPair(start1=116, start2=158, strand1=Minus, strand2=Plus)
      }
      val (fwd, rev) = if (forwardIsR1) (r1, r2) else (r2, r1)

      // The bases to clip from the 5' and 3' ends of the forward and reverse reads respectively
      val (fwdFivePrime, fwdThreePrime, revFivePrime, revThreePrime) = (27, 7, 2, 4)
      val (r1FivePrime, r1ThreePrime, r2FivePrime, r2ThreePrime) = {
        if (forwardIsR1) (fwdFivePrime, fwdThreePrime, revFivePrime, revThreePrime)
        else (revFivePrime, revThreePrime, fwdFivePrime, fwdThreePrime)
      }
      new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clippingMode=Soft, clipBasesPastMate=true,
        readOneFivePrime=r1FivePrime, readOneThreePrime=r1ThreePrime, readTwoFivePrime=r2FivePrime, readTwoThreePrime=r2ThreePrime
      ).clipPair(r1, r2)

      fwd.unmapped shouldBe true
      (rev.start, rev.end, rev.cigar.toString) shouldBe (158, 173, "42S16M2S")
    }
  }

  "ClippingMetrics.add" should "add two metrics" in {
    val fragment = ClippingMetrics(ReadType.Fragment, 1, 2,  3,  4,  5,  6, 7,  8,   9, 10, 11, 12, 13, 14, 15)
    val readOne  = ClippingMetrics(ReadType.ReadTwo,  2, 3,  4,  5,  6,  7, 8,  9,  10, 11, 12, 13, 14, 15, 16)
    val readTwo  = ClippingMetrics(ReadType.ReadTwo,  3, 4,  5,  6,  7,  8, 9,  10, 11, 12, 13, 14, 15, 16, 17)
    val all      = ClippingMetrics(ReadType.All,      6, 9, 12, 15, 18, 21, 24, 27, 30, 33, 36, 39, 42, 45, 48)

    // Check that adding fragment, readOne, and readTwo is correct
    val added    = ClippingMetrics(ReadType.All)
    added.add(fragment, readOne, readTwo)
    added.productIterator.toSeq should contain theSameElementsInOrderAs all.productIterator.toSeq

    // Check that two different metrics have all different values
    added.productIterator.zip(fragment.productIterator).count { case (left, right) => left != right } shouldBe added.productIterator.length
  }

  "ClipBam" should "clip overlapping reads, update mate info, and reset NM, UQ & MD" in {
    val random = new Random(1)
    val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
    builder.addPair(name="q1", start1=100, start2=140) // overlaps by ten
    builder.addPair(name="q2", start1=200, start2=242) // overlaps by eight
    builder.addPair(name="q3", start1=300, start2=344) // overlaps by six
    builder.addPair(name="q4", start1=400, start2=446) // overlaps by four
    builder.addPair(name="q5", start1=500, start2=548) // overlaps by two
    builder.addPair(name="q6", start1=600, start2=650) // does not overlap

    // Set appropriate bases and tags on each read
    val refFile = ReferenceSequenceFileFactory.getReferenceSequenceFile(ref)
    val chr1    = refFile.nextSequence().getBases
    builder.iterator.foreach { r =>
      val bases = ("A" * 50).getBytes
      val n     = random.nextInt(50)
      bases(n)  = 'C'
      r.bases = bases
      SequenceUtil.calculateMdAndNmTags(r.asSam, chr1, true, true)
      r(SAMTag.UQ.name) = SequenceUtil.sumQualitiesOfMismatches(r.asSam, chr1, 0)
    }

    val out        = makeTempFile("out.", ".bam")
    val metricsOut = makeTempFile("out.", ".txt")
    new ClipBam(
      input=builder.toTempFile(), output=out, metrics=Some(metricsOut), ref=ref,
      readOneFivePrime=2, readOneThreePrime=0, readTwoFivePrime=3, readTwoThreePrime=0,
      clipOverlappingReads=true
    ).execute()
    val clipped = SamSource(out).toSeq

    // Check that some reads got clipped due to being overlapped
    clipped.filter(_.negativeStrand).count(_.cigar.head.operator.toString == "H") shouldBe 5
    clipped.filterNot(_.negativeStrand).count(_.cigar.last.operator.toString == "H") shouldBe 5

    // Check that all reads got clipped due to the fixed clipping
    clipped.filter(_.negativeStrand).count(_.cigar.last.toString == "3H") shouldBe 6
    clipped.filterNot(_.negativeStrand).count(_.cigar.head.toString == "2H") shouldBe 6

    // Check that everything is in coordinate order
    clipped.sliding(2).foreach { case Seq(lhs, rhs) => lhs.start <= rhs.start shouldBe true}

    // Validate that mate information didn't get mangled
    clipped.groupBy(_.name).values.foreach { case Seq(lhs, rhs) =>
      for ((a,b) <- Seq((lhs, rhs), (rhs, lhs))) {
        a.mateStart shouldBe b.start
        a.mateNegativeStrand shouldBe b.negativeStrand
        a[String]("MC") shouldBe b.cigar.toString()
      }
    }

    // Validate that the NM/UQ/MD tags got re-calculated
    clipped.foreach { r =>
      val Seq(nm, uq, md) = Seq("NM", "UQ", "MD").map(t => r[AnyRef](t))
      SequenceUtil.calculateMdAndNmTags(r.asSam, chr1, true, true)
      r(SAMTag.UQ.name) = SequenceUtil.sumQualitiesOfMismatches(r.asSam, chr1, 0)
      val Seq(expNm, expUq, expMd) = Seq("NM", "UQ", "MD").map(t => r[AnyRef](t))

      nm shouldBe expNm
      uq shouldBe expUq
      md shouldBe expMd
    }

    val metrics = Metric.read[ClippingMetrics](metricsOut)
    val pair = ClippingMetrics(read_type=ReadType.Pair)
    pair.add(metrics.filter(m => m.read_type == ReadType.ReadOne || m.read_type == ReadType.ReadTwo):_*)
    val all = pair.copy(read_type=ReadType.All)
    metrics.foreach {
      case metric if metric.read_type == ReadType.Fragment =>
        metric shouldBe ClippingMetrics(read_type=ReadType.Fragment)
      case metric if metric.read_type == ReadType.ReadOne =>
        metric.reads shouldBe 6
        metric.reads_unmapped shouldBe 0
        metric.reads_clipped_pre shouldBe 0
        metric.reads_clipped_post shouldBe 6
        metric.reads_clipped_five_prime shouldBe 6
        metric.reads_clipped_three_prime shouldBe 0
        metric.reads_clipped_overlapping shouldBe 5 // all but q6
        metric.bases shouldBe 273 // 50*6 - (2+4+6+8+10)/2 - (2*6)
        metric.bases_clipped_pre shouldBe 0
        metric.bases_clipped_post shouldBe 27 // (2+4+6+8+10)/2 + (2*6)
        metric.bases_clipped_five_prime shouldBe 12 // 2*6
        metric.bases_clipped_three_prime shouldBe 0
        metric.bases_clipped_overlapping shouldBe 15 // (2+4+6+8+10)/2
      case metric if metric.read_type == ReadType.ReadTwo =>
        metric.reads shouldBe 6
        metric.reads_unmapped shouldBe 0
        metric.reads_clipped_pre shouldBe 0
        metric.reads_clipped_post shouldBe 6
        metric.reads_clipped_five_prime shouldBe 6
        metric.reads_clipped_three_prime shouldBe 0
        metric.reads_clipped_overlapping shouldBe 5 // all but q6
        metric.bases shouldBe 267 // 50*6 - (2+4+6+8+10)/2 - (3*6)
        metric.bases_clipped_pre shouldBe 0
        metric.bases_clipped_post shouldBe 33 // (2+4+6+8+10)/2 + (3*6)
        metric.bases_clipped_five_prime shouldBe 18 // 3*6
        metric.bases_clipped_three_prime shouldBe 0
        metric.bases_clipped_overlapping shouldBe 15 // (2+4+6+8+10)/2
      case metric if metric.read_type == ReadType.Pair =>
        metric.productIterator.toSeq should contain theSameElementsInOrderAs pair.productIterator.toSeq
      case metric if metric.read_type == ReadType.All =>
        metric.productIterator.toSeq should contain theSameElementsInOrderAs all.productIterator.toSeq
      case _ => unreachable("This case should never happen!")
    }
  }

  it should "clip fragment reads, and reset NM, UQ & MD" in {
    val random = new Random(1)
    val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
    builder.addFrag(start=100)
    builder.addFrag(start=200, strand=Minus)
    builder.addFrag(start=300, cigar="40S10M") // should be fully clipped

    // Set appropriate bases and tags on each read
    val refFile = ReferenceSequenceFileFactory.getReferenceSequenceFile(ref)
    val chr1    = refFile.nextSequence().getBases
    builder.iterator.foreach { r =>
      val bases = ("A" * 50).getBytes
      val n     = random.nextInt(50)
      bases(n)  = 'C'
      r.bases = bases
      SequenceUtil.calculateMdAndNmTags(r.asSam, chr1, true, true)
      r(SAMTag.UQ.name) = SequenceUtil.sumQualitiesOfMismatches(r.asSam, chr1, 0)
    }

    val out     = makeTempFile("out.", ".bam")
    val metrics = makeTempFile("out.", ".txt")
    new ClipBam(
      input=builder.toTempFile(), output=out, metrics=Some(metrics), ref=ref,
      readOneFivePrime=2, readOneThreePrime=10, readTwoFivePrime=5, readTwoThreePrime=5, // read two info will be ignored
      clipOverlappingReads=true // overlapping will be ignored
    ).execute()
    val clipped = SamSource(out).toSeq

    // Check that all reads got clipped due to the fixed clipping
    clipped.filter(_.mapped).filter(_.negativeStrand).count(_.cigar.last.toString == "2H") shouldBe 1
    clipped.filter(_.mapped).filterNot(_.negativeStrand).count(_.cigar.head.toString == "2H") shouldBe 1

    // Check that everything is in coordinate order
    clipped.sliding(2).foreach { case Seq(lhs, rhs) =>
      if (lhs.mapped && rhs.mapped) lhs.start <= rhs.start shouldBe true
      else if (lhs.unmapped) rhs.unmapped shouldBe true
    }

    // Validate that the NM/UQ/MD tags got re-calculated
    clipped.filter(_.mapped).foreach { r =>
      val Seq(nm, uq, md) = Seq("NM", "UQ", "MD").map(t => r[AnyRef](t))
      SequenceUtil.calculateMdAndNmTags(r.asSam, chr1, true, true)
      r(SAMTag.UQ.name) = SequenceUtil.sumQualitiesOfMismatches(r.asSam, chr1, 0)
      val Seq(expNm, expUq, expMd) = Seq("NM", "UQ", "MD").map(t => r[AnyRef](t))

      nm shouldBe expNm
      uq shouldBe expUq
      md shouldBe expMd
    }

    Metric.read[ClippingMetrics](metrics).foreach {
      case metric if metric.read_type == ReadType.Fragment | metric.read_type == ReadType.All =>
        metric.reads shouldBe 3
        metric.reads_unmapped shouldBe 1
        metric.reads_clipped_pre shouldBe 1
        metric.reads_clipped_post shouldBe 3
        metric.reads_clipped_five_prime shouldBe 2
        metric.reads_clipped_three_prime shouldBe 3
        metric.reads_clipped_overlapping shouldBe 0
        metric.bases shouldBe 76 // 50*2 - 12*2
        metric.bases_clipped_pre shouldBe 40 // from frag 3
        metric.bases_clipped_post shouldBe 74 // 12*2 + 50
        metric.bases_clipped_five_prime shouldBe 4
        metric.bases_clipped_three_prime shouldBe 30 // 10*3
        metric.bases_clipped_overlapping shouldBe 0
      case metric if metric.read_type == ReadType.ReadOne | metric.read_type == ReadType.ReadTwo | metric.read_type == ReadType.Pair =>
        metric shouldBe ClippingMetrics(read_type=metric.read_type)
      case _ => unreachable("This case should never happen!")
    }
  }

  Seq((Soft, "5S45M"), (SoftWithMask, "5S45M"), (Hard, "5H45M")).foreach { case (mode, secondaryCigar) =>
    it should s"clip a pair that has a secondary alignment without bases when the clipping mode is $mode" in {
      val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
      builder.addPair("q1", start1=100, start2=300, bases1="A"*50, bases2="A"*50)
      builder.addFrag("q1", start=1000, cigar="5S45M", bases=SamRecord.MissingBases, quals=SamRecord.MissingQuals,
        attrs=Map("NM" -> 1, "MD" -> "10C34", "UQ" -> 30, "az" -> "12345")).foreach { rec =>
        rec.paired      = true
        rec.firstOfPair = true
        rec.secondary   = true
      }

      val out = makeTempFile("out.", ".bam")
      new ClipBam(
        input=builder.toTempFile(), output=out, ref=ref, clippingMode=mode, autoClipAttributes=true,
        upgradeClipping=true, readOneFivePrime=10
      ).execute()

      val recs = SamSource(out).toSeq
      recs should have size 3

      val secondary = recs.find(_.secondary).value
      secondary.cigar.toString     shouldBe secondaryCigar
      secondary.basesString        shouldBe SamRecord.MissingBases
      secondary.qualsString        shouldBe SamRecord.MissingQuals
      secondary[Int]("NM")         shouldBe 1
      secondary[String]("MD")      shouldBe "10C34"
      secondary.get[Int]("UQ")     shouldBe None
      secondary[String]("az")      shouldBe "12345"

      val r1 = recs.find(r => !r.secondary && r.firstOfPair).value
      r1.cigar.toString shouldBe (if (mode == Hard) "10H40M" else "10S40M")
      recs.filterNot(_.secondary).foreach { rec =>
        rec[Int]("NM")    shouldBe 0
        rec[String]("MD") shouldBe rec.cigar.lengthOnTarget.toString
        rec[Int]("UQ")    shouldBe 0
      }
    }
  }

  it should "clip a primary pair without bases the same as one with bases" in {
    val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
    val missing = SamRecord.MissingBases
    val attrs   = Map[String, Any]("NM" -> 0, "MD" -> "50", "UQ" -> 0)
    builder.addPair("bases", start1=100, start2=120, bases1="A"*50, bases2="A"*50, attrs=attrs)
    builder.addPair("none",  start1=100, start2=120, bases1=missing, bases2=missing, quals1=SamRecord.MissingQuals, quals2=SamRecord.MissingQuals, attrs=attrs)

    val out = makeTempFile("out.", ".bam")
    new ClipBam(input=builder.toTempFile(), output=out, ref=ref, clipOverlappingReads=true).execute()

    val recs = SamSource(out).toSeq.groupBy(_.name)
    def alignments(name: String): Seq[(Boolean, Int, String)] = recs(name).map(r => (r.firstOfPair, r.start, r.cigar.toString))
    alignments("none") should contain theSameElementsInOrderAs alignments("bases")
    alignments("none") should contain theSameElementsInOrderAs Seq((true, 100, "35M15H"), (false, 135, "15H35M"))

    recs("none").foreach { rec =>
      rec.basesString shouldBe SamRecord.MissingBases
      rec.qualsString shouldBe SamRecord.MissingQuals
      Bams.AlignmentTags.foreach { tag => rec.contains(tag) shouldBe false } // removed since the read was clipped
    }
  }

  private def clipBases(rec: SamRecord, left: Int, right: Int): String = rec.basesString.slice(left, rec.length-right)
  private def clipQuals(rec: SamRecord, left: Int, right: Int): String = rec.qualsString.slice(left, rec.length-right)
  private def maskBases(rec: SamRecord, left: Int, right: Int): String = "N"*left + clipBases(rec, left, right) + "N"*right
  private def maskQuals(rec: SamRecord, left: Int, right: Int): String = "#"*left + clipQuals(rec, left, right) + "#"*right

  Seq((Soft, SoftWithMask), (Soft, Hard), (SoftWithMask, Hard)).foreach { case (prior, mode) =>
    it should s"upgrade existing clipping from $prior to $mode with --upgrade-clipping" in {
      val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
      val frag1 = builder.addFrag(name="q1", start=100).value
      val frag2 = builder.addFrag(name="q2", start=200, strand=Minus).value

      // clip them
      val softClipper = new SamRecordClipper(mode=prior, autoClipAttributes=true)
      val priorClipper = new SamRecordClipper(mode=prior, autoClipAttributes=true)
      Seq(frag1, frag2).foreach { frag =>
        // always soft-clip bases of soft at the start and end
        softClipper.clip5PrimeEndOfRead(frag, 10) shouldBe 10
        softClipper.clip3PrimeEndOfRead(frag, 4) shouldBe 4
        // now do some more clipping based on the "prior" mode
        priorClipper.clip5PrimeEndOfRead(frag, 5) shouldBe 0
        priorClipper.clip3PrimeEndOfRead(frag, 2) shouldBe 0
      }

      val out     = makeTempFile("out.", ".bam")
      val metrics = makeTempFile("out.", ".txt")
      new ClipBam(input=builder.toTempFile(), output=out, metrics=Some(metrics), ref=ref, clippingMode=mode, upgradeClipping=true).execute()
      val clipped = SamSource(out).toSeq

      clipped.length shouldBe 2

      (prior, mode) match {
        case (Soft, SoftWithMask) =>
          clipped.head.cigar.toString shouldBe "10S36M4S"
          clipped.head.basesString shouldBe maskBases(frag1, 10, 4)
          clipped.head.qualsString shouldBe maskQuals(frag1, 10, 4)
          clipped.last.cigar.toString shouldBe "4S36M10S"
          clipped.last.basesString shouldBe maskBases(frag2, 4, 10)
          clipped.last.qualsString shouldBe maskQuals(frag2, 4, 10)
        case (_, Hard) =>
          clipped.head.cigar.toString shouldBe "10H36M4H"
          clipped.head.basesString shouldBe clipBases(frag1, 10, 4)
          clipped.head.qualsString shouldBe clipQuals(frag1, 10, 4)
          clipped.last.cigar.toString shouldBe "4H36M10H"
          clipped.last.basesString shouldBe clipBases(frag2, 4, 10)
          clipped.last.qualsString shouldBe clipQuals(frag2, 4, 10)
        case _ => unreachable(s"Bug: $prior $mode")
      }
    }
  }

  Seq((Soft, Soft), (SoftWithMask, Soft), (SoftWithMask, SoftWithMask), (Hard, Hard), (Hard, SoftWithMask), (Hard, Soft)).foreach { case (prior, mode) =>
    it should s"not upgrade existing clipping from $prior to $mode with --upgrade-clipping" in {
      val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
      val frag1 = builder.addFrag(name="q1", start=100).value
      val frag2 = builder.addFrag(name="q2", start=200, strand=Minus).value

      // Clip some bases based on the "prior" mode
      val priorClipper = new SamRecordClipper(mode=prior, autoClipAttributes=true)
      Seq(frag1, frag2).foreach { frag =>
        priorClipper.clip5PrimeEndOfRead(frag, 10) shouldBe 10
        priorClipper.clip3PrimeEndOfRead(frag, 4) shouldBe 4
      }

      val out     = makeTempFile("out.", ".bam")
      val metrics = makeTempFile("out.", ".txt")
      new ClipBam(input=builder.toTempFile(), output=out, metrics=Some(metrics), ref=ref, clippingMode=mode, upgradeClipping=true).execute()
      val clipped = SamSource(out).toSeq

      clipped.length shouldBe 2

      prior match {
        case Soft =>
          clipped.head.cigar.toString shouldBe "10S36M4S"
          clipped.head.basesString shouldBe frag1.basesString
          clipped.head.qualsString shouldBe frag1.qualsString
          clipped.last.cigar.toString shouldBe "4S36M10S"
          clipped.last.basesString shouldBe frag2.basesString
          clipped.last.qualsString shouldBe frag2.qualsString
        case SoftWithMask =>
          clipped.head.cigar.toString shouldBe "10S36M4S"
          clipped.head.basesString shouldBe maskBases(frag1, 10, 4)
          clipped.head.qualsString shouldBe maskQuals(frag1, 10, 4)
          clipped.last.cigar.toString shouldBe "4S36M10S"
          clipped.last.basesString shouldBe maskBases(frag2, 4, 10)
          clipped.last.qualsString shouldBe maskQuals(frag2, 4, 10)
        case Hard =>
          clipped.head.cigar.toString shouldBe "10H36M4H"
          clipped.head.basesString shouldBe frag1.basesString
          clipped.head.qualsString shouldBe frag1.qualsString
          clipped.last.cigar.toString shouldBe "4H36M10H"
          clipped.last.basesString shouldBe frag2.basesString
          clipped.last.qualsString shouldBe frag2.qualsString
      }
    }
  }

  it should "clip FR reads that extend past the mate" in {
    val builder = new SamBuilder(readLength=50, sort=Some(Queryname))
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipBasesPastMate=true)
    val Seq(r1, r2) = builder.addPair(start1=100, start2=90)

    r1.end shouldBe 149
    r2.end shouldBe 139
    clipper.clipPair(r1, r2)
    r1.start shouldBe r2.start
    r1.end shouldBe r2.end
  }

  it should "clip FR reads that extend past their mate and remove overlap" in {
    val builder = new SamBuilder(readLength = 100, sort = Some(Queryname))
    val clipper = new ClipBam(
      input                = dummyBam,
      output               = dummyBam,
      ref                  = ref,
      clipBasesPastMate    = true,
      clipOverlappingReads = true
    )

    val Seq(r1, r2) = builder.addPair(start1 = 100, start2 = 90)

    r1.end shouldBe 100 + 100 - 1 // 199
    r2.end shouldBe 90 + 100 - 1 // 189
    clipper.clipPair(r1, r2)
    r1.start shouldBe 100 // the original start of R1
    r1.end shouldBe 144 // lower halfway point between 100 and 189
    r2.start shouldBe 145 // upper halfway point between 100 and 189
    r2.end shouldBe 90 + 100 - 1 // 189: the original end of R2
  }

  it should "clip FR reads that extend past their mate with asymmetrical five prime hard clipping" in {
    val builder = new SamBuilder(readLength = 200, sort = Some(Queryname))
    val clipper = new ClipBam(
      input             = dummyBam,
      output            = dummyBam,
      ref               = ref,
      clipBasesPastMate = true,
      // NB: it is important to note that 3 and 5 prime hard clippings occur first, then clipping bases past mates
      readOneFivePrime  = 10,
      readTwoFivePrime  = 50,
    )

    val Seq(r1, r2) = builder.addPair(start1 = 100, start2 = 90)

    r1.end shouldBe 100 + 200 - 1 // 299
    r2.end shouldBe 90 + 200 - 1 // 289
    clipper.clipPair(r1, r2)
    r1.start shouldBe 100 + 10 // 110: the original start +10bp hard clipping of R1
    r1.end shouldBe 90 + 200 - 50 - 1 // 239: R1's end is now the same as R2's end since we are not clipping overlap
    r2.start shouldBe 100 + 10 // 110: R2's start is now the same as R1's start since we are not clipping overlap
    r2.end shouldBe 90 + 200 - 50 - 1 // 239: the original end -50bp of hard clipping of R2
  }

  it should "clip FR reads that extend past their mate with some irrelevant three prime clipping and removal of overlap" in {
    val builder = new SamBuilder(readLength = 200, sort = Some(Queryname))
    val clipper = new ClipBam(
      input                = dummyBam,
      output               = dummyBam,
      ref                  = ref,
      clipBasesPastMate    = true,
      clipOverlappingReads = true,
      // NB: it is important to note that 3 and 5 prime hard clippings occurs first, then clipping bases past/overlapping mates
      readTwoThreePrime    = 50
    )

    val Seq(r1, r2) = builder.addPair(start1 = 100, start2 = 90)

    r1.end shouldBe 100 + 200 - 1 // 299
    r2.end shouldBe 90 + 200 - 1 // 289
    clipper.clipPair(r1, r2)
    r1.start shouldBe 100 // the original start of R1
    r1.end shouldBe 194 // the lower halfway point between the original R1 start and original R2 end
    r2.start shouldBe 195 // the upper halfway point between the original R1 start and original R2 end
    r2.end shouldBe 90 + 200 - 1 // 289: the original end of R2
  }

  it should "clip FR reads that extend past their mate, overlap, and have clipping on the 3-prime side of one and the 5-prime side of another" in {
    val builder = new SamBuilder(readLength = 200, sort = Some(Queryname))
    val clipper = new ClipBam(
      input                = dummyBam,
      output               = dummyBam,
      ref                  = ref,
      clipBasesPastMate    = true,
      clipOverlappingReads = true,
      // NB: it is important to note that 3 and 5 prime hard clippings occurs first, then clipping bases past/overlapping mates
      readTwoThreePrime    = 175,
      readOneFivePrime     = 25,
    )

    val Seq(r1, r2) = builder.addPair(start1 = 140, start2 = 90)

    r1.end shouldBe 140 + 200 - 1 // 339
    r2.end shouldBe 90 + 200 - 1 // 289
    clipper.clipPair(r1, r2)
    r1.start shouldBe 140 + 25 // the original start of R1 +25bp of hard clipping
    r1.end shouldBe 90 + 175 - 1 // the original start of R2 +175bp of hard clipping 3-prime end of R2 minus one
    r2.start shouldBe 90 + 175 // the original start of R2 +175bp of hard clipping 3-prime end of R2
    r2.end shouldBe 90 + 200 - 1 // 289: the original end of R2
  }

  it should "unmap reads when the hard clipping length requested is greater than the length of the reads" in {
    val builder = new SamBuilder(readLength = 100, sort = Some(Queryname))
    val clipper = new ClipBam(
      input                = dummyBam,
      output               = dummyBam,
      ref                  = ref,
      // NB: it shouldn't matter what these values are set to since 5-prime hard-clipping should consume both reads
      clipBasesPastMate    = true,
      clipOverlappingReads = true,
      // NB: it is important to note that 3 and 5 prime hard clippings occurs first, then clipping bases past/overlapping mates
      readOneFivePrime    = 101,
      readTwoFivePrime    = 101,
    )

    val Seq(r1, r2) = builder.addPair(start1 = 100, start2 = 300)

    r1.end shouldBe 100 + 100 - 1 // 201
    r2.end shouldBe 300 + 100 - 1 // 401
    clipper.clipPair(r1, r2)
    r1.unmapped shouldBe true
    r2.unmapped shouldBe true
    r1.start shouldBe UnmappedStart
    r1.end shouldBe UnmappedStart
    r2.start shouldBe UnmappedStart
    r2.end shouldBe UnmappedStart
  }

  "ClipBam.clipPair" should "clip a dovetail FR pair without MC tags the same as with them" in {
    val clipper = new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clipOverlappingReads=true, clipBasesPastMate=true)
    val ((a1, a2), (b1, b2)) = DovetailPairs.withAndWithoutMateCigar()
    clipper.clipPair(a1, a2)
    clipper.clipPair(b1, b2)
    a1.cigar.toString should not be DovetailPairs.ForwardCigar
    b1.cigar shouldBe a1.cigar
    b2.cigar shouldBe a2.cigar
  }

  Seq(Soft, Hard, SoftWithMask).foreach { mode =>
    Seq(true, false).foreach { withMateCigar =>
      it should s"clip mirrored pairs symmetrically after fixed clipping with $mode (withMateCigar=$withMateCigar)" in {
        def run(mirrored: Boolean): (SamRecord, SamRecord) = {
          val builder = new SamBuilder(readLength=50)
          val Seq(r1, r2) = if (mirrored) {
            builder.addPair(start1=522, cigar1="48M2S", strand1=Plus, start2=494, strand2=Minus)
          }
          else {
            builder.addPair(start1=431, cigar1="2S48M", strand1=Minus, start2=457, strand2=Plus)
          }
          if (!withMateCigar) Seq(r1, r2).foreach(_.remove("MC"))
          new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clippingMode=mode,
            readOneFivePrime=24, readOneThreePrime=4, clipBasesPastMate=true).clipPair(r1, r2)
          (r1, r2)
        }

        val (r1, r2) = run(mirrored=false)
        val (m1, m2) = run(mirrored=true)
        r1.unmapped shouldBe true
        m1.unmapped shouldBe true
        if (mode == Hard) {
          r2.unmapped shouldBe true
          m2.unmapped shouldBe true
        }
        else {
          (r2.start, r2.end, r2.cigar.toString) shouldBe (457, 478, "22M28S")
          (m2.start, m2.end, m2.cigar.toString) shouldBe (522, 543, "28S22M")
        }
      }
    }
  }

  Seq(true, false).foreach { withMateCigar =>
    it should s"clip bases past the mate when fixed 5' clipping moves the 5' ends past each other (withMateCigar=$withMateCigar)" in {
      // R1 is +/100-149 and R2 is -/90-139, an FR pair that reads through; after clipping 25 bases from each 5' end
      // R1 starts at 125, after R2's new end of 114
      def run(mode: ClippingMode): (SamRecord, SamRecord) = {
        val builder = new SamBuilder(readLength=50)
        val Seq(r1, r2) = builder.addPair(start1=100, start2=90)
        if (!withMateCigar) Seq(r1, r2).foreach(_.remove("MC"))
        new ClipBam(input=dummyBam, output=dummyBam, ref=ref, clippingMode=mode,
          readOneFivePrime=25, readTwoFivePrime=25, clipBasesPastMate=true).clipPair(r1, r2)
        (r1, r2)
      }

      // Soft-clipped bases still count toward the mate's extent, so only the read-through past it is clipped
      val (s1, s2) = run(Soft)
      (s1.start, s1.end, s1.cigar.toString) shouldBe (125, 139, "25S15M10S")
      (s2.start, s2.end, s2.cigar.toString) shouldBe (100, 114, "10S15M25S")

      // Hard-clipped bases do not, so both reads lie entirely past their mate's boundary.
      val (h1, h2) = run(Hard)
      h1.unmapped shouldBe true
      h2.unmapped shouldBe true
    }
  }
}
