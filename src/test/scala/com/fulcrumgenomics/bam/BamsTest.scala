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

import com.fulcrumgenomics.FgBioDef._
import com.fulcrumgenomics.alignment.Cigar
import com.fulcrumgenomics.bam.api.{SamOrder, SamRecord}
import com.fulcrumgenomics.testing.SamBuilder.{Minus, Plus}
import com.fulcrumgenomics.testing.{DovetailPairs, SamBuilder, UnitSpec}
import com.fulcrumgenomics.util.{Io, Sequences}
import htsjdk.samtools.SAMFileHeader.GroupOrder
import htsjdk.samtools.SamPairUtil.PairOrientation
import htsjdk.samtools.reference.{ReferenceSequence, ReferenceSequenceFile, ReferenceSequenceFileWalker}
import htsjdk.samtools.{SAMFileHeader, SamPairUtil}

import java.util

class BamsTest extends UnitSpec {
  /* Dummy implementation of a reference sequence file walker that always returns chr1 w/2000 As. */
  private object DummyRefWalker extends ReferenceSequenceFileWalker(null.asInstanceOf[ReferenceSequenceFile]) {
    private val bases = new Array[Byte](2000)
    util.Arrays.fill(bases, 'A'.toByte)
    private val ref = new ReferenceSequence("chr1", 0, bases)
    override def get(sequenceIndex: Int): ReferenceSequence = ref
  }

  "Bams.queryGroupedIterator" should "work on a reader that is already query sorted" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.queryGroupedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  it should "not need to sort a reader that is query grouped" in {
    val builder = new SamBuilder(sort=None)
    builder.header.setGroupOrder(GroupOrder.query)
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.queryGroupedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("q1", "p1", "p1", "q2")
  }

  it should "sort a coordinate sorted input" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.queryGroupedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  it should "sort an unsorted input" in {
    val builder = new SamBuilder(sort=None)
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.queryGroupedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  "Bams.querySortedIterator" should "work on a reader that is already query sorted" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.querySortedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  it should "use the htsjdk sorting of querynames" in {
    // NB: We expect the queryname sort ordering of SamRecord objects to be stable and to reflect the
    //     default in both htsjdk and Picard. For more information, see the discussion at:
    //     https://github.com/samtools/hts-specs/pull/361#issuecomment-447065728
    val builder = new SamBuilder()

    val actual   = Seq("A1", "A2", "A7", "A9", "A10", "A12", "A88")
    val expected = Seq("A1", "A10", "A12", "A2", "A7", "A88", "A9")

    actual.foreach(name => builder.addFrag(name, start=100))
    Bams.querySortedIterator(in=builder.toSource).map(_.name).toSeq shouldBe expected
  }

  it should "sort a reader that is query grouped" in {
    val builder = new SamBuilder(sort=None)
    builder.header.setGroupOrder(GroupOrder.query)
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.querySortedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  it should "sort a coordinate sorted input" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.querySortedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  it should "remove its temporary files when reading the input fails while sorting" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    (1 to 10).foreach(i => builder.addFrag(name=s"q$i", start=100 + i))
    val tmpDir  = java.nio.file.Files.createTempDirectory("bams_test.")
    tmpDir.toFile.deleteOnExit()
    val records = builder.iterator.take(5) ++ Iterator.continually[SamRecord](throw new IllegalStateException("failed"))
    an[IllegalStateException] shouldBe thrownBy {
      Bams.querySortedIterator(records, builder.header, maxInMemory=2, tmpDir=tmpDir)
    }
    java.nio.file.Files.list(tmpDir).toArray shouldBe empty
  }

  it should "sort an unsorted input" in {
    val builder = new SamBuilder(sort=None)
    builder.addFrag(name="q1", start=100)
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="q2", start=200)

    Bams.querySortedIterator(in=builder.toSource).map(_.name).toSeq shouldBe Seq("p1", "p1", "q1", "q2")
  }

  "Bams.templateIterator" should "return template objects in order" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="f1", start=100)
    builder.addPair(name="p2", start1=500, start2=200)
    builder.addPair(name="p0", start1=700, start2=999)

    val templates = Bams.templateIterator(builder.toSource).toSeq
    templates should have size 4
    templates.map(_.name) shouldBe Seq("f1", "p0", "p1", "p2")

    templates.foreach {t =>
      (t.r1Supplementals ++ t.r1Secondaries ++ t.r2Supplementals ++ t.r2Secondaries).isEmpty shouldBe true
      if (t.name startsWith "f") {
        t.r1.exists(r => !r.paired) shouldBe true
        t.r2.isEmpty shouldBe true
      }
      else {
        t.r1.exists(r => r.firstOfPair) shouldBe true
        t.r2.exists(r => r.secondOfPair) shouldBe true
      }
    }
  }

  "Bams.templateSortedIterator" should "return template objects in a sorted order" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    builder.addPair(name="p1", start1=100, start2=300)
    builder.addFrag(name="f1", start=100)
    builder.addPair(name="p2", start1=500, start2=200)
    builder.addPair(name="p0", start1=700, start2=999)

    val templates = Bams.templateSortedIterator(builder.toSource).toSeq
    templates should have size 4
    templates.map(_.name) shouldBe Seq("f1", "p0", "p1", "p2")

    templates.foreach {t =>
      (t.r1Supplementals ++ t.r1Secondaries ++ t.r2Supplementals ++ t.r2Secondaries).isEmpty shouldBe true
      if (t.name startsWith "f") {
        t.r1.exists(r => !r.paired) shouldBe true
        t.r2.isEmpty shouldBe true
      }
      else {
        t.r1.exists(r => r.firstOfPair) shouldBe true
        t.r2.exists(r => r.secondOfPair) shouldBe true
      }
    }
  }

  it should "only return templates in a queryname sorted order" in {
    val builder1 = new SamBuilder(sort = Some(SamOrder.Unknown))
    builder1.addPair(name = "A9")
    builder1.addPair(name = "A88")
    val iterator1 = Bams.templateSortedIterator(builder1.iterator, builder1.header, maxInMemory = 10, Io.tmpDir)
    iterator1.toList.map(_.name) should contain theSameElementsInOrderAs Seq("A88", "A9")

    val builder2 = new SamBuilder(sort = Some(SamOrder.Unknown))
    builder2.addPair(name = "A88")
    builder2.addPair(name = "A9")
    val iterator2 = Bams.templateSortedIterator(builder2.iterator, builder2.header, maxInMemory = 10, Io.tmpDir)
    iterator2.toList.map(_.name) should contain theSameElementsInOrderAs Seq("A88", "A9")
  }

  it should "handle reads with secondary and supplementary records" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    Range.inclusive(1, 5).foreach { i=>
      builder.addPair(s"p$i", start1=i*100,  start2=i*100  + 500)
      builder.addPair(s"p$i", start1=i*1000, start2=i*1000 + 500).foreach(_.secondary = true)
      builder.addPair(s"p$i", start1=i*10,   start2=i*10   + 500).foreach(_.supplementary = true)
    }

    val templates = Bams.templateIterator(builder.toSource).toSeq
    templates.map(_.name) shouldBe Seq("p1", "p2", "p3", "p4", "p5")
    templates.foreach { t =>
      t.r1.exists(r => r.firstOfPair  && !r.secondary & !r.supplementary) shouldBe true
      t.r2.exists(r => r.secondOfPair && !r.secondary & !r.supplementary) shouldBe true
      Seq(t.r1Secondaries, t.r2Secondaries, t.r1Supplementals, t.r2Supplementals).foreach(rs => rs.size shouldBe 1)

      t.r1Secondaries.foreach  (r => (r.firstOfPair  && r.secondary) shouldBe true)
      t.r2Secondaries.foreach  (r => (r.secondOfPair && r.secondary) shouldBe true)
      t.r1Supplementals.foreach(r => (r.firstOfPair  && r.supplementary) shouldBe true)
      t.r2Supplementals.foreach(r => (r.secondOfPair && r.supplementary) shouldBe true)
    }
  }

  "Bams.templateRandomIterator" should "return template objects in a random order" in {
    val builder = new SamBuilder(sort = Some(SamOrder.Coordinate))
    builder.addPair(name = "p1", contig=0, start1 = 100, start2 = 500)
    builder.addPair(name = "p2", contig=0, start1 = 200, start2 = 600)
    builder.addPair(name = "p3", contig=0, start1 = 300, start2 = 700)
    builder.addPair(name = "p4", contig=0, start1 = 400, start2 = 800)
    builder.addPair(name = "p5", contig=0, start1 = 400, start2 = 800)
    builder.addPair(name = "p6", contig=0, start1 = 400, start2 = 800)
    builder.addPair(name = "p7", contig=0, start1 = 400, start2 = 800)
    builder.addPair(name = "p8", contig=0, start1 = 400, start2 = 800)

    val ts1 = Bams.templateRandomIterator(builder.toSource, randomSeed=1).toIndexedSeq
    val ts2 = Bams.templateRandomIterator(builder.toSource, randomSeed=12345).toIndexedSeq

    ts1 should have size 8
    ts2 should have size 8
    ts1.map(_.name).sorted shouldBe ts2.map(_.name).sorted
    ts1.map(_.name) should not be ts2.map(_.name)
  }

  "Bams.regenerateNmUqMdTags" should "null out fields on unmapped reads" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate))
    val rec = builder.addFrag(unmapped=true).get
    rec("NM") = 7
    rec("MD") = "6A7C8T9G"
    rec("UQ") = 237
    Bams.regenerateNmUqMdTags(rec, DummyRefWalker.get(rec.refIndex))
    rec.get[Int]("NM")    shouldBe None
    rec.get[String]("MD") shouldBe None
    rec.get[Int]("UQ")    shouldBe None
  }

  it should "regenerate tags on mapped reads" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10, baseQuality=20)
    val rec = builder.addFrag(start=100).get
    rec("NM") = 7
    rec("MD") = "6A7C8T9G"
    rec("UQ") = 237
    rec.bases = "AAACAAAATA"
    Bams.regenerateNmUqMdTags(rec, DummyRefWalker.get(rec.refIndex))
    rec[Int]("NM")    shouldBe 2
    rec[String]("MD") shouldBe "3A4A1"
    rec[Int]("UQ")    shouldBe 40
  }

  it should "remove UQ from a mapped read without base qualities" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10)
    val rec = builder.addFrag(start=100, bases="AAACAAAATA", attrs=Map("NM" -> 7, "MD" -> "6A7C8T9G", "UQ" -> 237)).get
    rec.quals = Array.emptyByteArray
    Bams.regenerateNmUqMdTags(rec, DummyRefWalker.get(rec.refIndex))
    rec[Int]("NM")     shouldBe 2
    rec[String]("MD")  shouldBe "3A4A1"
    rec.get[Int]("UQ") shouldBe None
  }

  it should "leave NM and MD as they are, and remove UQ, on a mapped read without bases" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10)
    val rec     = builder.addFrag(start=100, bases=SamRecord.MissingBases, quals=SamRecord.MissingQuals, attrs=Map("NM" -> 2, "MD" -> "3A4A1", "UQ" -> 40)).get
    Bams.regenerateNmUqMdTags(rec, DummyRefWalker.get(rec.refIndex))
    rec[Int]("NM")     shouldBe 2
    rec[String]("MD")  shouldBe "3A4A1"
    rec.get[Int]("UQ") shouldBe None
    rec.basesString    shouldBe SamRecord.MissingBases
    rec.qualsString    shouldBe SamRecord.MissingQuals
  }

  it should "not add tags to a mapped read without bases or existing tags" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10)
    val rec     = builder.addFrag(start=100, bases=SamRecord.MissingBases, quals=SamRecord.MissingQuals).get
    Bams.regenerateNmUqMdTags(rec, DummyRefWalker.get(rec.refIndex))
    Bams.AlignmentTags.foreach { tag => rec.contains(tag) shouldBe false }
  }

  Seq("lower" -> "acgtacgtacgtacgt", "upper" -> "ACGTACGTACGTACGT", "mixed" -> "aCgTAcGtacgtacgt").foreach { case (refCase, refBases) =>
    it should s"write upper case MD bases, and the same NM and UQ, for a reference in $refCase case" in {
      val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=6, baseQuality=20)
      val rec     = builder.addFrag(start=1, cigar="4M2D2M", bases="ATGNGT").get
      val ref     = new ReferenceSequence("chr1", 0, refBases.getBytes)
      Bams.regenerateNmUqMdTags(rec, ref)
      rec[String]("MD")    shouldBe "1C1T0^AC2"
      rec[Int]("NM")       shouldBe 4
      rec[Int]("UQ")       shouldBe 40
      ref.getBaseString    shouldBe refBases // the reference is shared across records, so must not be modified
    }
  }

  it should "treat a lower case reference n the same as an upper case N" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=4, baseQuality=20)
    Seq("AnnT", "ANNT").foreach { refBases =>
      val rec = builder.addFrag(start=1, cigar="4M", bases="ANCT").get
      Bams.regenerateNmUqMdTags(rec, new ReferenceSequence("chr1", 0, refBases.getBytes))
      rec[String]("MD") shouldBe "2N1"
      rec[Int]("NM")    shouldBe 1
      rec[Int]("UQ")    shouldBe 20
    }
  }

  "Bams.insertCoordinates" should "fail on fragments and inappropriate pairs" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10, baseQuality=20)
    builder.addFrag(start=100).foreach(r => an[Exception] shouldBe thrownBy { Bams.insertCoordinates(r) })
    builder.addPair(start1=100, start2=100, unmapped2=true).foreach(r => an[Exception] shouldBe thrownBy { Bams.insertCoordinates(r) })
    builder.addPair(start1=100, start2=200).foreach { rec =>
      rec.mateRefIndex = rec.refIndex + 1
      an[Exception] shouldBe thrownBy { Bams.insertCoordinates(rec) }
    }
  }

  it should "calculate insert coordinates correctly" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Coordinate), readLength=10, baseQuality=20)
    builder.addPair(start1=100, start2=191).foreach { r => Bams.insertCoordinates(r) shouldBe (100, 200) }
  }


  "Bams.positionFromOtherEndOfTemplate" should "return None for anything that's not an FR mapped pair" in {
    val builder = new SamBuilder()
    builder.addFrag(start=100).foreach(r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
    builder.addPair(start1=100, start2=200, unmapped2=true).foreach(r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
    builder.addPair(start1=100, start2=200, strand1=Plus,  strand2=Plus).foreach (r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
    builder.addPair(start1=100, start2=200, strand1=Minus, strand2=Minus).foreach(r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
    builder.addPair(start1=100, start2=200, strand1=Plus,  strand2=Plus).foreach (r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
    builder.addPair(start1=100, start2=200, strand1=Minus, strand2=Plus).foreach (r => Bams.positionFromOtherEndOfTemplate(r, 10) shouldBe None)
  }

  it should "correctly calculate the position from the other end of the template for FR pairs" in {
    val builder = new SamBuilder(readLength=50)
    val Seq(r1, r2) = builder.addPair(start1=101, start2=151) // Insert = (101..200), Length = 100

    Bams.positionFromOtherEndOfTemplate(r1, 101) shouldBe Some(100)
    Bams.positionFromOtherEndOfTemplate(r1, 111) shouldBe Some( 90)
    Bams.positionFromOtherEndOfTemplate(r1, 151) shouldBe Some( 50)
    Bams.positionFromOtherEndOfTemplate(r1, 200) shouldBe Some(  1)

    Bams.positionFromOtherEndOfTemplate(r2, 200) shouldBe Some(100)
    Bams.positionFromOtherEndOfTemplate(r2, 190) shouldBe Some( 90)
    Bams.positionFromOtherEndOfTemplate(r2, 150) shouldBe Some( 50)
    Bams.positionFromOtherEndOfTemplate(r2, 101) shouldBe Some(  1)
  }

  "Bams.sorterByTag" should "should sort by a tag" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100).foreach { r => r("ZZ") = 3}
    builder.addPair(name="p1", start1=100, start2=300).foreach { r => r("ZZ") = 2}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 1}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 4}

    Bams.sortByTag[Int](iterator=builder.iterator, header=builder.header, tag="ZZ")
      .map(r => r[Int]("ZZ")).toSeq should contain theSameElementsInOrderAs Seq(1, 2, 2, 3, 4)
  }

  it should "fail if the tag is required (no missing value)" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100).foreach { r => r("ZZ") = 3}
    builder.addPair(name="p1", start1=100, start2=300) // *** NO TAGS ***
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 1}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 4}

    an[IllegalStateException] should be thrownBy Bams.sortByTag[Int](iterator=builder.iterator, header=builder.header, tag="ZZ")
  }

  it should "handle missing tags when a missing value is given" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100).foreach { r => r("ZZ") = 3}
    builder.addPair(name="p1", start1=100, start2=300) // *** NO TAGS ***
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 1}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 4}

    Bams.sortByTag[Int](iterator=builder.iterator, header=builder.header, tag="ZZ", defaultValue=Some(2))
      .map(r => r.get[Int]("ZZ").getOrElse(2)).toSeq should contain theSameElementsInOrderAs Seq(1, 2, 2, 3, 4)
  }


  it should "should sort by a tag with a transform applied to the tag" in {
    val builder = new SamBuilder(sort=Some(SamOrder.Queryname))
    builder.addFrag(name="q1", start=100).foreach { r => r("ZZ") = 3}
    builder.addPair(name="p1", start1=100, start2=300).foreach { r => r("ZZ") = 2}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 1}
    builder.addFrag(name="q2", start=200).foreach { r => r("ZZ") = 4}

    val f: Int => Float = a => -(a/2.0f)

    Bams.sortByTransformedTag[Int,Float](iterator=builder.iterator, header=builder.header, tag="ZZ", transform=f)
      .map(r => r[Int]("ZZ")).toSeq should contain theSameElementsInOrderAs Seq(4, 3, 2, 2, 1)
  }

  "Bams.requireTemplateGrouped" should "require the header to be queryname sorted or query grouped" in {
    def header(order: SamOrder): SAMFileHeader = {
      val h = new SAMFileHeader()
      order.applyTo(h)
      h
    }
    Bams.requireQueryGrouped(header=header(SamOrder.Queryname), "test")
    Bams.requireQueryGrouped(header=header(SamOrder.RandomQuery), "test") // this is group ordered
    an[Exception] should be thrownBy Bams.requireQueryGrouped(header=header(SamOrder.Coordinate), "test")
  }

  "Template.primaryReads" should "return an iterator over just the primary reads" in {
    val builder = new SamBuilder()
    builder.addPair("q1", contig=0, start1=100, start2=200)
    builder.addPair("q1", contig=1, start1=2000, start2=3000).foreach(_.supplementary = true)
    builder.addPair("q1", contig=2, start1=2000, start2=3000).foreach(_.secondary = true)
    val t1 = Template(builder.iterator)
    t1.allSupplementaryAndSecondary should have size 4
    t1.primaryReads should have size 2
    t1.primaryReads.toSeq should contain theSameElementsInOrderAs builder.iterator.filter(_.refIndex == 0).toSeq
  }

  "Template.pairOrientation" should "return None if the template is not a pair" in {
    val recs = new SamBuilder().addFrag(contig=0, start=100)
    val template = Template(recs.iterator)
    template.pairOrientation shouldBe None
  }

  it should "return None if either read is unmapped or the reads are on different chromosomes" in {
    val recs = new SamBuilder().addPair(contig=1, start1=1000, start2=2000)
    val Seq(r1, r2) = recs
    val template = Template(recs.iterator)
    template.pairOrientation.isDefined shouldBe true

    r1.unmapped = true
    template.pairOrientation shouldBe None
    r2.unmapped = true
    template.pairOrientation shouldBe None
    r1.mapped = true
    r2.mapped = true
    template.pairOrientation.isDefined shouldBe true

    r2.refIndex = 2
    template.pairOrientation shouldBe None
  }

  it should "return the correct pair orientation for pairs mapped on the same chrom" in {
    val Seq(r1, r2) = new SamBuilder().addPair(contig=1, start1=1000, start2=2000, strand1=Plus, strand2=Minus)
    val template = Template(Iterator(r1, r2))
    template.pairOrientation shouldBe Some(PairOrientation.FR)

    r1.negativeStrand = true
    r2.positiveStrand = true
    SamPairUtil.setMateInfo(r1.asSam, r2.asSam)
    template.pairOrientation shouldBe Some(PairOrientation.RF)

    r1.positiveStrand = true
    r2.positiveStrand = true
    SamPairUtil.setMateInfo(r1.asSam, r2.asSam)
    template.pairOrientation shouldBe Some(PairOrientation.TANDEM)

    r1.negativeStrand = true
    r2.negativeStrand = true
    SamPairUtil.setMateInfo(r1.asSam, r2.asSam)
    template.pairOrientation shouldBe Some(PairOrientation.TANDEM)
  }

  "Template.unmapped" should "unmap all primary reads and reset pair information" in {
    val recs = new SamBuilder().addPair(contig=1, start1=1000, start2=2000, strand1=Plus, strand2=Minus)
    val template = Template(recs.iterator)

    val unmapped = template.unmapped
    val Seq(r1, r2) = unmapped.primaryReads.toSeq
    r1.unmapped     shouldBe true
    r1.mateUnmapped shouldBe true
    r2.unmapped     shouldBe true
    r2.mateUnmapped shouldBe true

    r1.refIndex     shouldBe SamRecord.UnmappedReferenceIndex
    r1.mateRefIndex shouldBe SamRecord.UnmappedReferenceIndex
    r2.refIndex     shouldBe SamRecord.UnmappedReferenceIndex
    r2.mateRefIndex shouldBe SamRecord.UnmappedReferenceIndex

    r1.start     shouldBe SamRecord.UnmappedStart
    r1.mateStart shouldBe SamRecord.UnmappedStart
    r2.start     shouldBe SamRecord.UnmappedStart
    r2.mateStart shouldBe SamRecord.UnmappedStart

    r1.cigar shouldBe Cigar.empty
    r2.cigar shouldBe Cigar.empty

    r1.mapq shouldBe SamRecord.ZeroMappingQuality
    r2.mapq shouldBe SamRecord.ZeroMappingQuality

    r2.basesString shouldBe Sequences.revcomp(template.r2.get.basesString)
    r2.quals.reverseIterator.toSeq should contain theSameElementsInOrderAs template.r2.get.quals.toSeq
  }

  it should "discard supplementary and secondary alignment records" in {
    val builder = new SamBuilder()
    builder.addPair("q1", contig=0, start1=100, start2=200)
    builder.addPair("q1", contig=1, start1=2000, start2=3000).foreach(_.supplementary = true)
    builder.addPair("q1", contig=2, start1=2000, start2=3000).foreach(_.secondary = true)
    val template = Template(builder.iterator)

    val unmapped = template.unmapped
    unmapped.allReads should have size 2
    unmapped.r1Secondaries should have size 0
    unmapped.r2Secondaries should have size 0
    unmapped.r1Supplementals should have size 0
    unmapped.r2Supplementals should have size 0

    unmapped.allReads.foreach { r =>
      r.secondary shouldBe false
      r.supplementary shouldBe false
    }
  }

  "Template.fixMateInfo" should "copy mate information over" in {
    val builder = new SamBuilder()
    builder.addPair(name="q1", contig=1, contig2=Some(2), start1=100, start2=200, cigar1="50M50S", cigar2="50S50M", mapq1=51, mapq2=52)
    builder.addPair(name="q1", contig=3, contig2=Some(4), start1=300, start2=400, cigar1="50S50M", cigar2="50M50S", mapq1=21, mapq2=22)
      .foreach(_.supplementary = true)
    builder.addPair(name="q2", contig=1, contig2=Some(2), start1=100, start2=200, cigar1="50M50S", cigar2="50S50M", mapq1=51, mapq2=52, attrs=Map(("ms", 2)))

    val recs = builder.toIndexedSeq.tapEach { r =>
      r.mateMapped   = false
      r.mateStart    = SamRecord.UnmappedStart
      r.mateRefIndex = SamRecord.UnmappedReferenceIndex
      r.remove("MC")
      r.remove("MQ")
    }

    val q1Template = Template(recs.iterator.filter(_.name == "q1"))
    val q2Template = Template(recs.iterator.filter(_.name == "q2"))
    val templates = Seq(q1Template, q2Template)

    templates.foreach { template =>
      template.fixMateInfo()

      template.allReads.foreach { r =>
        r.mateMapped shouldBe true

        if (r.firstOfPair) {
          r.mateRefIndex shouldBe 2
          r.mateStart shouldBe 200
          r.mateCigar.value.toString() shouldBe "50S50M"
        }
        else {
          r.mateRefIndex shouldBe 1
          r.mateStart shouldBe 100
          r.mateCigar.value.toString() shouldBe "50M50S"
        }

        if (r.name == "q1") {
          r.get[Int]("ms").isEmpty shouldBe true
        }
        else {
          r.name shouldBe "q2"
          r.get[Int]("ms").value shouldBe 2
        }
      }
    }
  }

  it should "set correct TLEN on supplementary alignments based on recalculated primary TLEN" in {
    // Create a pair on the same contig so TLEN can be calculated, plus supplementary alignments
    val builder = new SamBuilder(readLength=50)
    // Primary pair: R1 at 100, R2 at 200, both 50bp, so insert size = 200 + 50 - 100 = 150
    builder.addPair(name="q1", contig=0, start1=100, start2=200)
    // Supplementary alignments on different contigs
    builder.addPair(name="q1", contig=1, contig2=Some(2), start1=300, start2=400)
      .foreach(_.supplementary = true)

    val recs = builder.toIndexedSeq

    // Simulate aligner output: clear mate info and set TLEN to 0
    recs.foreach { r =>
      r.mateStart    = SamRecord.UnmappedStart
      r.mateRefIndex = SamRecord.UnmappedReferenceIndex
      r.remove("MC")
      r.remove("MQ")
      r.asSam.setInferredInsertSize(0)  // Simulate stale TLEN from aligner
    }

    val template = Template(recs.iterator)
    template.fixMateInfo()

    // Verify primary reads have correct TLEN (insert size = 150)
    template.r1.value.insertSize shouldBe 150
    template.r2.value.insertSize shouldBe -150

    // Verify supplementary alignments have correct TLEN derived from mate primary
    // R1 supplemental should have TLEN = -r2.primary.TLEN = -(-150) = 150
    // R2 supplemental should have TLEN = -r1.primary.TLEN = -(150) = -150
    template.r1Supplementals.foreach { supp =>
      supp.insertSize shouldBe 150
    }
    template.r2Supplementals.foreach { supp =>
      supp.insertSize shouldBe -150
    }
  }

  "Template.pairOrientation" should "return FR for a dovetail pair without MC tags with R1 on either strand" in {
    val (fwd, rev) = DovetailPairs.pair(withMateCigar=false)
    Template(Iterator(fwd, rev)).pairOrientation shouldBe Some(PairOrientation.FR)

    // Swap the read ends so that R1 is on the reverse strand
    fwd.firstOfPair = false; fwd.secondOfPair = true
    rev.firstOfPair = true;  rev.secondOfPair = false
    Template(Iterator(rev, fwd)).pairOrientation shouldBe Some(PairOrientation.FR)
  }
}
