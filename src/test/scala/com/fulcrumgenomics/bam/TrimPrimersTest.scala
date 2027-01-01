/*
 * The MIT License
 *
 * Copyright (c) 2016 Fulcrum Genomics LLC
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

import com.fulcrumgenomics.FgBioDef._
import com.fulcrumgenomics.bam.api.{SamOrder, SamRecord}
import com.fulcrumgenomics.testing.SamBuilder.{Minus, Plus}
import com.fulcrumgenomics.testing.{DovetailPairs, SamBuilder, UnitSpec}
import com.fulcrumgenomics.util.{Amplicon, AmpliconDetector, Io, Metric}
import htsjdk.samtools.util.CoordMath
import htsjdk.samtools.{CigarOperator => Op}

import java.nio.file.Paths

class TrimPrimersTest extends UnitSpec {
  val amplicons: Seq[Amplicon] = Seq(
    Amplicon("chr1", 100, 119, 200, 219),
    Amplicon("chr1", 200, 219, 300, 320),
    Amplicon("chr1", 300, 319, 400, 421),
    Amplicon("chr1", 400, 419, 500, 522)
  )

  val refFasta = Paths.get("src/test/resources/com/fulcrumgenomics/bam/trim_primers_test.fa")

  val maxPrimerLength = CoordMath.getLength(500, 522)
  val readLength = 50

  def primers: FilePath = {
    val tmp = makeTempFile("primers.", ".txt")
    Metric.write(path=tmp, amplicons)
    tmp
  }

  "TrimPrimers" should "trim reads that match primer locations" in {
    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))
    builder.addPair("q1", start1=100, start2=CoordMath.getStart(219, readLength))
    builder.addPair("q2", start1=200, start2=CoordMath.getStart(320, readLength))
    builder.addPair("q3", start1=300, start2=CoordMath.getStart(421, readLength))
    builder.addPair("q4", start1=400, start2=CoordMath.getStart(522, readLength))
    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false).execute()

    val reads = readBamRecs(newBam)
    reads should have size 8
    reads.foreach { rec =>
      if (rec.negativeStrand) rec.cigar.elems.last.operator shouldBe Op.SOFT_CLIP
      else                    rec.cigar.elems.head.operator shouldBe Op.SOFT_CLIP
    }
  }

  it should "trim reads that are off from primer locations by a little bit" in {
    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))
    builder.addPair("q1", start1=100+2, start2=CoordMath.getStart(219, readLength)-1)
    builder.addPair("q2", start1=200+1, start2=CoordMath.getStart(320, readLength)+2)
    builder.addPair("q3", start1=300+2, start2=CoordMath.getStart(421, readLength)+1)
    builder.addPair("q4", start1=400-1, start2=CoordMath.getStart(522, readLength)-2)
    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false).execute()

    val reads = readBamRecs(newBam)
    reads should have size 8
    reads.foreach { rec =>
      if (rec.negativeStrand) rec.cigar.elems.last.operator shouldBe Op.SOFT_CLIP
      else                    rec.cigar.elems.head.operator shouldBe Op.SOFT_CLIP
    }
  }

  it should "trim FR reads regardless of which is first/second of pair" in {
    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))
    builder.addPair("q1", start2=100, strand2=Plus, start1=CoordMath.getStart(219, readLength), strand1=Minus)
    builder.addPair("q2", start2=200, strand2=Plus, start1=CoordMath.getStart(320, readLength), strand1=Minus)
    builder.addPair("q3", start2=300, strand2=Plus, start1=CoordMath.getStart(421, readLength), strand1=Minus)
    builder.addPair("q4", start2=400, strand2=Plus, start1=CoordMath.getStart(522, readLength), strand1=Minus)
    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false).execute()

    val reads = readBamRecs(newBam)
    reads should have size 8
    reads.foreach { rec =>
      if (rec.negativeStrand) rec.cigar.elems.last.operator shouldBe Op.SOFT_CLIP
      else                    rec.cigar.elems.head.operator shouldBe Op.SOFT_CLIP
    }
  }

  it should "trim anything that's not an on-amplicon FR pair by the longest primer length" in {
    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))
    builder.addPair("q1", start1=100, start2=CoordMath.getStart(219, readLength)+20)            // Too far from primer sites
    builder.addPair("q2", start1=200, start2=CoordMath.getStart(320, readLength), strand2=Plus) // FF pair
    builder.addPair("q3", start1=300, start2=300, unmapped2=true)                               // Unmapped mate
    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false).execute()

    val reads = readBamRecs(newBam)
    reads should have size 6
    reads.filter(r => r.mapped).foreach { rec =>
      val elem = if (rec.negativeStrand) rec.cigar.elems.last else rec.cigar.elems.head
      elem.operator shouldBe Op.SOFT_CLIP
      elem.length   shouldBe maxPrimerLength
    }
  }

  it should "trim back reads that are more than fully overlapped after clipping" in {
    val builder = new SamBuilder(readLength=120, sort=Some(SamOrder.Coordinate))
    builder.addPair("q1", start1=100, start2=100)
    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false).execute()

    val reads = readBamRecs(newBam)
    reads should have size 2
    reads.foreach ( rec => rec.cigar.toString shouldBe "20S80M20S" )
  }

  it should "recalculate NM/UQ/MD if a reference is given" in {
    import SamOrder._
    val zeroErrors   = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    val oneErrors    = "AAAAAGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    val twoErrors    = "AAAAAGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGAAAAA"
    val threeErrors  = "AAAAAGAAAAAAAAAAAAAAAAAAGAAAAAAAAAAAAAAAAAAAGAAAAA"

    val orders = Seq(Some(Queryname), Some(Coordinate), None)
    for (inOrder <- orders; outOrder <- orders) {
      val builder = new SamBuilder(readLength=readLength, sort=inOrder)
      builder.addPair("q1", start1=100, start2=CoordMath.getStart(219, readLength), bases1=zeroErrors,  bases2=zeroErrors.reverse )
      builder.addPair("q2", start1=200, start2=CoordMath.getStart(320, readLength), bases1=oneErrors,   bases2=oneErrors.reverse  )
      builder.addPair("q3", start1=300, start2=CoordMath.getStart(421, readLength), bases1=twoErrors,   bases2=twoErrors.reverse  )
      builder.addPair("q4", start1=400, start2=CoordMath.getStart(522, readLength), bases1=threeErrors, bases2=threeErrors.reverse)

      val bam = builder.toTempFile()
      val newBam = makeTempFile("trimmed.", ".bam")
      new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false, ref=Some(refFasta), sortOrder=outOrder).execute()

      val reads = readBamRecs(newBam)
      reads should have size 8
      reads.foreach { rec =>
        rec.get[Int]("NM")    shouldBe defined
        rec.get[String]("MD") shouldBe defined
        rec.get[Int]("UQ")    shouldBe defined

        val expectedNm = (rec.negativeStrand, rec.name) match {
          case (false, "q1") => 0
          case (true , "q1") => 0
          case (false, "q2") => 0
          case (true , "q2") => 0
          case (false, "q3") => 1
          case (true , "q3") => 1
          case (false, "q4") => 2
          case (true , "q4") => 2
          case (_,        _) => unreachable()
        }

        rec[Int]("NM") shouldBe expectedNm
      }
    }
  }

  it should "fail if no primers are given in the primer file" in {
    val primerFile = makeTempFile("primers.", ".txt")
    val bam = new SamBuilder().toTempFile()
    Metric.write[Amplicon](primerFile)
    an[Exception] shouldBe thrownBy {
      new TrimPrimers(input=bam, output=bam, primers=primerFile, hardClip=false).execute()
    }
  }

  it should "fail if the headers are missing from the primer file" in {
    val primerFile = makeTempFile("primers.", ".txt")
    val bam = new SamBuilder().toTempFile()
    Io.writeLines(primerFile, Seq(Seq("chr1", 1000.toString, 1020.toString, 1200.toString, 1220.toString).mkString("\t")))
    an[Exception] shouldBe thrownBy {
      new TrimPrimers(input=bam, output=bam, primers=primerFile, hardClip=false).execute()
    }
  }

  it should "trim only R1s when --first-of-pair is given" in {
    val amplicons: Seq[Amplicon] = Seq(
      Amplicon("chr1", 100, 119, -1, -1),
      Amplicon("chr1", -1, -1, 300, 320),
      Amplicon("chr1", -1, -1, 601, 619),
    )
    val primers: FilePath = {
      val tmp = makeTempFile("primers.", ".txt")
      Metric.write(path=tmp, amplicons)
      tmp
    }

    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))

    // amplicon 1 - R1 should be trimmed (matches left primer)
    builder.addPair("q1", start1=100, start2=CoordMath.getStart(219, readLength), strand1=Plus, strand2=Minus)
    // amplicon 1 - R1 should be trimmed the maximum, since it matches the right primer (0-length)
    builder.addPair("q2", start2=100, start1=CoordMath.getStart(200, readLength), strand1=Minus, strand2=Plus)
    // amplicon 1 - R1 should be trimmed (matches left primer), since R2's coordinate is not considered
    builder.addPair("q3", start1=100, start2=500, strand1=Plus, strand2=Minus)

    // amplicon 2 - R1 should be trimmed (matches right primer)
    builder.addPair("q4", start1=CoordMath.getStart(619, readLength), start2=500, strand1=Minus, strand2=Plus)
    // amplicon 2 - R1 should be trimmed the maximum, since it matches the left primer (0-length)
    builder.addPair("q5", start2=CoordMath.getStart(619, readLength), start1=500, strand1=Plus, strand2=Minus)
    // amplicon 2 - R1 should be trimmed (matches right primer), since R2's coordinate is not considered
    builder.addPair("q6", start1=CoordMath.getStart(619, readLength), start2=400, strand1=Minus, strand2=Plus)

    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false, firstOfPair=true).execute()

    val reads = readBamRecs(newBam).sortBy(rec => (rec.name, rec.secondOfPair))
    reads should have size 12

    def validate(rec: SamRecord, name: String, firstOfPair: Boolean, fivePrimeSoftClipLength: Int = 0) = {
      rec.name shouldBe name
      rec.firstOfPair shouldBe firstOfPair
      val elem = if (rec.negativeStrand) rec.cigar.elems.last else rec.cigar.elems.head
      if (rec.firstOfPair) {
        elem.operator shouldBe Op.SOFT_CLIP
        elem.length shouldBe fivePrimeSoftClipLength
      }
      else {
        elem.operator should not be Op.SOFT_CLIP
      }
    }

    validate(rec=reads(0),  name="q1", firstOfPair=true, fivePrimeSoftClipLength=20) // amplicon 1
    validate(rec=reads(1),  name="q1", firstOfPair=false)
    validate(rec=reads(2),  name="q2", firstOfPair=true, fivePrimeSoftClipLength=21) // maximum
    validate(rec=reads(3),  name="q2", firstOfPair=false)
    validate(rec=reads(4),  name="q3", firstOfPair=true, fivePrimeSoftClipLength=20) // amplicon 1
    validate(rec=reads(5),  name="q3", firstOfPair=false)
    validate(rec=reads(6),  name="q4", firstOfPair=true, fivePrimeSoftClipLength=19) // amplicon 2
    validate(rec=reads(7),  name="q4", firstOfPair=false)
    validate(rec=reads(8),  name="q5", firstOfPair=true, fivePrimeSoftClipLength=21) // maximum
    validate(rec=reads(9),  name="q5", firstOfPair=false)
    validate(rec=reads(10), name="q6", firstOfPair=true, fivePrimeSoftClipLength=19) // amplicon 2
    validate(rec=reads(11), name="q6", firstOfPair=false)
  }

  it should "trim fragment reads" in {
    val amplicons: Seq[Amplicon] = Seq(
      Amplicon("chr1", 100, 119, -1, -1),
      Amplicon("chr1", -1, -1, 300, 320),
      Amplicon("chr1", -1, -1, 601, 619),
    )
    val primers: FilePath = {
      val tmp = makeTempFile("primers.", ".txt")
      Metric.write(path=tmp, amplicons)
      tmp
    }

    val builder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Coordinate))

    // amplicon 1 - should be trimmed (matches left primer)
    builder.addFrag("q1", start=100, strand=Plus)
    // amplicon 1 - should be trimmed the maximum, since it matches the right primer (0-length)
    builder.addFrag("q2", start=CoordMath.getStart(200, readLength), strand=Minus)
    // amplicon 1 - should be trimmed (matches left primer)
    builder.addFrag("q3", start=100, strand=Plus)

    // amplicon 2 - should be trimmed (matches right primer)
    builder.addFrag("q4", start=CoordMath.getStart(619, readLength), strand=Minus)
    // amplicon 2 - should be trimmed the maximum, since it matches the left primer (0-length)
    builder.addFrag("q5", start=500, strand=Plus)
    // amplicon 2 - should be trimmed (matches right primer)
    builder.addFrag("q6", start=CoordMath.getStart(619, readLength), strand=Minus)

    val bam = builder.toTempFile()
    val newBam = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=bam, output=newBam, primers=primers, hardClip=false, firstOfPair=true).execute()

    val reads = readBamRecs(newBam).sortBy(rec => (rec.name, rec.paired && rec.secondOfPair))
    reads should have size 6

    def validate(rec: SamRecord, name: String,  fivePrimeSoftClipLength: Int) = {
      rec.name shouldBe name
      rec.paired shouldBe false
      val elem = if (rec.negativeStrand) rec.cigar.elems.last else rec.cigar.elems.head
      elem.operator shouldBe Op.SOFT_CLIP
      elem.length shouldBe fivePrimeSoftClipLength
    }

    validate(rec=reads(0), name="q1", fivePrimeSoftClipLength=20) // amplicon 1
    validate(rec=reads(1), name="q2", fivePrimeSoftClipLength=21) // maximum
    validate(rec=reads(2), name="q3", fivePrimeSoftClipLength=20) // amplicon 1
    validate(rec=reads(3), name="q4", fivePrimeSoftClipLength=19) // amplicon 2
    validate(rec=reads(4), name="q5", fivePrimeSoftClipLength=21) // maximum
    validate(rec=reads(5), name="q6", fivePrimeSoftClipLength=19) // amplicon 2
  }

  it should "trim a dovetail FR pair without MC tags the same as with them" in {
    val tool = new TrimPrimers(input=makeTempFile("in.", ".bam"), output=makeTempFile("out.", ".bam"), primers=primers, hardClip=true)
    val detector = AmpliconDetector(amplicons=Seq(Amplicon("chr1", 28, 32, 140, 149)), slop=0, unclippedCoordinates=true)
    val ((a1, a2), (b1, b2)) = DovetailPairs.withAndWithoutMateCigar()
    tool.trimReadsForTemplate(detector, Seq(a1, a2))
    tool.trimReadsForTemplate(detector, Seq(b1, b2))
    a1.cigar.toString should not be DovetailPairs.ForwardCigar
    b1.cigar shouldBe a1.cigar
    b2.cigar shouldBe a2.cigar
  }

  /** Primers whose lengths differ on the left (10bp) and right (30bp), plus a longer primer elsewhere so that reads
    * trimmed by the maximum primer length (40bp) can be told apart from those trimmed by either one. */
  private val unequalPrimers: Seq[Amplicon] = Seq(
    Amplicon("chr1", 100, 109, 200, 229),
    Amplicon("chr1", 1000, 1039, 1100, 1139)
  )

  /** As `unequalPrimers`, but with only the right primers, as `--first-of-pair` requires one primer per amplicon. */
  private val unequalRightPrimers: Seq[Amplicon] = Seq(
    Amplicon("chr1", -1, -1, 200, 229),
    Amplicon("chr1", -1, -1, 1100, 1139)
  )

  /** A primary alignment at one of the `unequalPrimers`, and the cigar expected after trimming (None if unmapped). */
  private case class Primary(start: Int, strand: SamBuilder.Strand, cigar: String, expected: Option[String]) {
    private val primerLength: Int = if (strand == Plus) 10 else 30

    /** The cigar expected for a 50M supplementary of this read, which is trimmed by this read's primer length. */
    def supplementary(strand: SamBuilder.Strand): Option[String] = Some {
      if (strand == Plus) s"${primerLength}S${readLength - primerLength}M" else s"${readLength - primerLength}M${primerLength}S"
    }

    /** The cigars expected for the two supplementaries of this read from [[addSupplementaries]]. */
    def supplementaries: Seq[Option[String]] = Seq(Plus, Minus).map(supplementary)
  }

  private val forward     = Primary(start=100, strand=Plus,  cigar="50M",    expected=Some("10S40M"))
  private val forwardLost = Primary(start=100, strand=Plus,  cigar="10M40S", expected=None)
  private val reverse     = Primary(start=180, strand=Minus, cigar="50M",    expected=Some("20M30S"))
  private val reverseLost = Primary(start=200, strand=Minus, cigar="20S30M", expected=None)

  private def queryNameBuilder: SamBuilder = new SamBuilder(readLength=readLength, sort=Some(SamOrder.Queryname))

  /** Adds a forward and then a reverse 50M supplementary for both R1 and R2, so that one of the supplementaries of each
    * read is on the opposite strand to its primary. */
  private def addSupplementaries(builder: SamBuilder): Unit = {
    builder.addPair("q1", start1=2000, strand1=Plus,  start2=3000, strand2=Plus).foreach(_.supplementary = true)
    builder.addPair("q1", start1=4000, strand1=Minus, start2=5000, strand2=Minus).foreach(_.supplementary = true)
  }

  /** Trims the records and returns their cigars (None if unmapped), with primaries before supplementaries, then R1 before
    * R2, and then by position. */
  private def trim(recs: Iterable[SamRecord], amplicons: Seq[Amplicon], firstOfPair: Boolean = false): Seq[Option[String]] = {
    val primers = makeTempFile("primers.", ".txt")
    Metric.write(path=primers, amplicons)
    val builder = queryNameBuilder
    builder ++= recs
    val out = makeTempFile("trimmed.", ".bam")
    new TrimPrimers(input=builder.toTempFile(), output=out, primers=primers, firstOfPair=firstOfPair).execute()
    readBamRecs(out)
      .sortBy(rec => (rec.supplementary, rec.paired && rec.secondOfPair, rec.start))
      .map(rec => if (rec.unmapped) None else Some(rec.cigar.toString))
  }

  Seq(
    ("neither read loses its alignment",   reverse,     forward),
    ("a reverse R1 loses its alignment",   reverseLost, forward),
    ("a forward R1 loses its alignment",   forwardLost, reverse),
    ("a reverse R2 loses its alignment",   forward,     reverseLost),
    ("a forward R2 loses its alignment",   reverse,     forwardLost),
    ("both reads lose their alignments",   reverseLost, forwardLost),
  ).foreach { case (description, r1, r2) =>
    it should s"trim each read in a pair, and its supplementaries, by its own primer's length when $description" in {
      val builder = queryNameBuilder
      builder.addPair("q1", start1=r1.start, strand1=r1.strand, cigar1=r1.cigar, start2=r2.start, strand2=r2.strand, cigar2=r2.cigar)
      addSupplementaries(builder)

      trim(builder, unequalPrimers) should contain theSameElementsInOrderAs {
        Seq(r1.expected, r2.expected) ++ r1.supplementaries ++ r2.supplementaries
      }
    }
  }

  it should "trim the R1 supplementaries by the R1 primer's length when a reverse R1 loses its alignment with --first-of-pair" in {
    val builder = queryNameBuilder
    builder.addPair("q1", start1=reverseLost.start, strand1=Minus, cigar1=reverseLost.cigar, start2=100, strand2=Plus)
    addSupplementaries(builder)

    trim(builder, unequalRightPrimers, firstOfPair=true) should contain theSameElementsInOrderAs {
      Seq(None, Some("50M")) ++ reverseLost.supplementaries ++ Seq(Some("50M"), Some("50M"))
    }
  }

  // The expected R2 supplementaries are those of the R2 primary that would pair with the R1, on the opposite strand
  Seq(
    ("a forward R1 keeps its alignment",   forward,     reverse),
    ("a forward R1 loses its alignment",   forwardLost, reverse),
    ("a reverse R1 keeps its alignment",   reverse,     forward),
    ("a reverse R1 loses its alignment",   reverseLost, forward),
  ).foreach { case (description, r1, absentR2) =>
    /** Builds a template with an R1 primary, and supplementaries of R1 and R2, but without the R2 primary. */
    def templateWithoutR2Primary: Iterable[SamRecord] = {
      val builder = queryNameBuilder
      builder.addPair("q1", start1=r1.start, strand1=r1.strand, cigar1=r1.cigar, start2=absentR2.start, strand2=absentR2.strand)
      addSupplementaries(builder)
      builder.filter(rec => rec.firstOfPair || rec.supplementary)
    }

    it should s"trim supplementaries by their own read's primer length when the R2 primary is absent and $description" in {
      trim(templateWithoutR2Primary, unequalPrimers) should contain theSameElementsInOrderAs {
        Seq(r1.expected) ++ r1.supplementaries ++ absentR2.supplementaries
      }
    }

    it should s"trim only the R1 records with --first-of-pair when the R2 primary is absent and $description" in {
      val primers = if (r1.strand == Minus) unequalRightPrimers else {
        Seq(Amplicon("chr1", 100, 109, -1, -1), Amplicon("chr1", 1000, 1039, -1, -1))
      }
      trim(templateWithoutR2Primary, primers, firstOfPair=true) should contain theSameElementsInOrderAs {
        Seq(r1.expected) ++ r1.supplementaries ++ Seq(Some("50M"), Some("50M"))
      }
    }
  }

  Seq(
    ("a forward fragment keeps its alignment",  forward),
    ("a forward fragment loses its alignment",  forwardLost),
    ("a reverse fragment keeps its alignment",  reverse),
    ("a reverse fragment loses its alignment",  reverseLost),
  ).foreach { case (description, frag) =>
    it should s"trim a fragment's supplementaries by the fragment's primer length when $description" in {
      val builder = queryNameBuilder
      builder.addFrag("q1", start=frag.start, strand=frag.strand, cigar=frag.cigar)
      builder.addFrag("q1", start=2000, strand=Plus).foreach(_.supplementary = true)
      builder.addFrag("q1", start=4000, strand=Minus).foreach(_.supplementary = true)

      trim(builder, unequalPrimers) should contain theSameElementsInOrderAs (Seq(frag.expected) ++ frag.supplementaries)
    }
  }
}
