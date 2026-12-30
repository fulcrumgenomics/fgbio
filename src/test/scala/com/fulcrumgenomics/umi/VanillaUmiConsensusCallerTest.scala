/*
 * The MIT License
 *
 * Copyright (c) 2016 Fulcrum Genomics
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

package com.fulcrumgenomics.umi

import com.fulcrumgenomics.alignment.Cigar
import com.fulcrumgenomics.bam.api.SamRecord.MissingQuals
import com.fulcrumgenomics.testing.SamBuilder.{Minus, Plus}
import com.fulcrumgenomics.testing.{SamBuilder, UnitSpec}
import com.fulcrumgenomics.umi.UmiConsensusCaller.SourceRead
import com.fulcrumgenomics.umi.VanillaUmiConsensusCallerOptions._
import com.fulcrumgenomics.util.NumericTypes._
import htsjdk.samtools.SAMUtils
import htsjdk.samtools.util.CloserUtil
import org.apache.commons.math3.util.FastMath._
import org.scalatest.OptionValues

/**
  * Tests for ConsensusCaller.
  */
class VanillaUmiConsensusCallerTest extends UnitSpec with OptionValues {
  /** Helper function to make a set of consensus caller options. */
  def cco = VanillaUmiConsensusCallerOptions

  /** Helper function to make a consensus caller. */
  def cc(options: VanillaUmiConsensusCallerOptions = new VanillaUmiConsensusCallerOptions()) = {
    new VanillaUmiConsensusCaller(options=options, readNamePrefix="testconsensus")
  }

  /** Helper function to make a SourceRead. */
  def src(bases: String, quals: Iterable[Int]) = SourceRead(id="x", bases.getBytes(), quals.toArray.map(_.toByte), Cigar(s"${bases.length}M"))

  /** Helper function to make a SourceRead from bases and Phred-33 ascii quals. */
  def src(bases: String, quals: String) = SourceRead(id="x", bases.getBytes(), SAMUtils.fastqToPhred(quals), Cigar(s"${bases.length}M"))

  /** Helper function to make a SourceRead from bases and Phred-33 ascii quals. */
  def src(cigar: String) = {
    val cig = Cigar(cigar)
    val len = cig.lengthOnQuery
    SourceRead(id="x", ("A"*len).getBytes, Array.tabulate(len)(_ => 30.toByte), cigar=cig)
  }

  /** Builds `n` source reads of length `n`, each backed by a [[com.fulcrumgenomics.bam.api.SamRecord]] with a unique
    * read name, where the read at index `i` carries a single mismatching base at offset `i`.  The `errors` array of a
    * consensus built from a subset of these reads therefore identifies exactly which reads went into it. */
  def srcsWithUniqueErrors(n: Int, namePrefix: String): IndexedSeq[SourceRead] = {
    val builder = new SamBuilder(readLength=n)
    val caller  = cc()
    IndexedSeq.tabulate(n) { i =>
      val bases = ("A" * n).updated(i, 'C')
      val rec   = builder.addFrag(name=f"$namePrefix$i", start=100, bases=bases, attrs=Map(ConsensusTags.MolecularId -> "1")).value
      caller.toSourceRead(rec, minBaseQuality=2.toByte, qualityTrim=false).value
    }
  }

  /**
    * Function to calculated the expected quality of a consensus base in non-log math, that should work for
    * modest values of Q and N.
    *
    * @param q The quality score of the correct bases (assumed all the same)
    * @param n The number of observations at that quality
    * @return the phred-scaled number (byte) of the consensus base
    */
  def expectedConsensusQuality(q: Int, n: Int): Byte = {
    val p   = BigDecimal(pow(10.0, q  / -10.0))
    val ok  = BigDecimal(1) - p
    val err = p / 3 // error could be one of three bases

    val numerator   = ok.pow(n)
    val denominator = numerator + (err.pow(2) * 3)
    val pError = 1 - (numerator / denominator)
    val phred = -10 * log10(pError.toDouble)
    phred.toByte
  }

  "VanillaUmiConsensusCaller.consensusCalls" should "produce a consensus from one read" in {
    val source = src("GATTACA", Seq(10, 10, 10, 10, 10, 10, 10))
    val caller = cc(cco(errorRatePreUmi=PhredScore.MaxValue, minReads=1, minConsensusBaseQuality=0.toByte))
    val consensus = caller.consensusCall(Seq(source))
    consensus.isDefined shouldBe true
    consensus.value.bases shouldBe source.bases
    consensus.value.quals shouldBe source.quals
  }

  it should "produce a consensus from two reads" in {
    val source    = src("GATTACA", Seq(10, 10, 10, 10, 10, 10, 10))
    val sources   = Seq(source, source)

    val expectedQual = expectedConsensusQuality(10, 2)
    val expectedQuals = source.quals.map(_ => expectedQual)

    val consensus = cc(cco(minReads=1, minConsensusBaseQuality=0.toByte)).consensusCall(sources)
    consensus.isDefined shouldBe true
    consensus.value.bases shouldBe source.bases
    consensus.value.quals should contain theSameElementsInOrderAs expectedQuals
  }

  it should "produce a consensus from three reads, with one disagreement" in {
    val quals = Array(10, 10, 10, 10, 10, 10, 10)
    val source1 = src("GATTACA", quals)
    val source2 = src("GATTTCA", quals)
    val err = LogProbability.normalizeByScalar(LogProbability.fromPhredScore(10), 3)
    val ok  = LogProbability.not(LogProbability.fromPhredScore(10))
    val numeratorAgreement = LogProbability.and(Array(ok, ok, ok))
    val denominatorAgreement = LogProbability.or(numeratorAgreement, LogProbability.and(Array(LnThree, err, err, err)))
    val agreementQual = LogProbability.not(LogProbability.normalizeByLogProbability(numeratorAgreement, denominatorAgreement))

    val numeratorDisagreement =  LogProbability.and(Array(ok, ok, err))
    val denominatorDisagreement = LogProbability.or(Array(
      numeratorDisagreement,
      LogProbability.and(Array(err, err, ok)),
      LogProbability.and(Array(LnThree, err, err, err)))
    )
    val disagreementQual = LogProbability.not(numeratorDisagreement - denominatorDisagreement)

    val expectedQuals = source1.bases.zip(source2.bases).map {
      case (left, right) =>
        if (left == right) agreementQual
        else disagreementQual
    }.map(PhredScore.fromLogProbability)

    val caller = cc(cco(errorRatePreUmi=PhredScore.MaxValue, minReads=1, minConsensusBaseQuality=0.toByte))
    val consensus = caller.consensusCall(Seq(source1, source1, source2))
    consensus.isDefined shouldBe true
    consensus.value.bases shouldBe source1.bases
    consensus.value.quals should contain theSameElementsInOrderAs expectedQuals
  }

  it should "produce a shortened consensus from two reads of differing lengths" in {
    val quals = Array(10, 10, 10, 10, 10, 10, 10)
    val caller = cc(cco(minReads=2, minConsensusBaseQuality=0.toByte))
    val consensus = caller.consensusCall(Seq(src("GATTACA", quals), src("GATTAC", quals.slice(0, quals.length-1))))

    val newQual = expectedConsensusQuality(10, 2)
    val newQuals = Array(newQual, newQual, newQual, newQual, newQual, newQual)

    consensus.isDefined shouldBe true
    consensus.value.baseString shouldBe "GATTAC"
    consensus.value.quals shouldBe newQuals
  }

  /** This is to test that we don't generate a ton of Q0 or Q2 Ns at the end when we drop below minReads, but
    * instead produce a shortened read.
    */
  it should "produce a consensus even when most of the bases have < minReads" in {
    val src1 = src("A" * 10, (1 to 10).map(_ => 30))
    val src2 = src("A" * 20, (1 to 20).map(_ => 30))

    val caller = cc(cco(minReads=2, minConsensusBaseQuality=10.toByte))
    val consensus = caller.consensusCall(Seq(src1, src2))

    consensus.isDefined shouldBe true
    consensus.value.baseString shouldBe "AAAAAAAAAA"
  }

  it should "downsample input reads so that each consensus is made from <= max reads" in {
    // Source reads must carry their source record to be ranked for downsampling, so build them from SamRecords.
    val reads = srcsWithUniqueErrors(n=10, namePrefix="q")

    for (max <- Seq(3, 1000); n <- Range.inclusive(1, 10)) {
      val srcs      = reads.take(n)
      val caller    = cc(cco(minReads=1, maxReads=max))
      val consensus = caller.consensusCall(srcs)

      consensus match {
        case None                => fail("Consensus should have been generated")
        case Some(c) if n <= max => c.depths.forall(_ <= n)   shouldBe true
        case Some(c)             => c.depths.forall(_ <= max) shouldBe true
      }
    }
  }

  it should "downsample to the same reads no matter how many families the caller downsampled previously" in {
    val options = cco(minReads=1, maxReads=3)

    // A caller that has not downsampled anything yet
    val freshCaller = cc(options)
    val srcs        = srcsWithUniqueErrors(n=10, namePrefix="q")
    val expected    = freshCaller.consensusCall(srcs).value

    // A caller that downsampled an unrelated family first
    val usedCaller  = cc(options)
    usedCaller.consensusCall(srcsWithUniqueErrors(n=10, namePrefix="p")).value
    val actual      = usedCaller.consensusCall(srcs).value

    // Sanity check that the family really was downsampled, otherwise there's nothing to be non-deterministic about
    expected.depths.forall(_ == 3) shouldBe true
    expected.errors.count(_ > 0) shouldBe 3

    actual.errors shouldBe expected.errors
    actual.quals  shouldBe expected.quals
  }

  it should "downsample to the same reads no matter what order the reads are given in" in {
    val options = cco(minReads=1, maxReads=3)
    val srcs    = srcsWithUniqueErrors(n=10, namePrefix="q")

    val inOrder  = cc(options).consensusCall(srcs).value
    val reversed = cc(options).consensusCall(srcs.reverse).value

    inOrder.errors.count(_ > 0) shouldBe 3
    reversed.errors shouldBe inOrder.errors
  }

  it should "retain the reads whose names hash lowest when downsampling" in {
    val srcs      = srcsWithUniqueErrors(n=10, namePrefix="q")
    val consensus = cc(cco(minReads=1, maxReads=3)).consensusCall(srcs).value

    // Read i carries its only mismatch at offset i, so the offsets with errors name the reads that were retained.
    // Independently derived from htsjdk's Murmur3(42) hashes of "q0".."q9": q0, q2 and q3 rank lowest.
    val retained = consensus.errors.toIndexedSeq.zipWithIndex.collect { case (errors, offset) if errors > 0 => offset }
    retained shouldBe Seq(0, 2, 3)
  }

  it should "fail rather than silently tie ranks when downsampling a read with no source record" in {
    // A SourceRead built without a backing SamRecord cannot be ranked.  Ranking it with a placeholder would tie such
    // reads together and let the stable sort pick by input order, reintroducing the order dependence the hash removes.
    val srcs = IndexedSeq.tabulate(6) { i => src(("A" * 6).updated(i, 'C'), Seq.fill(6)(30)) }
    an[IllegalStateException] shouldBe thrownBy { cc(cco(minReads=1, maxReads=3)).consensusCall(srcs) }
  }

  it should "retain the same templates on both ends of a pair when downsampling" in {
    val caller  = cc(cco(minReads=1, maxReads=3))
    val builder = new SamBuilder(readLength=10)
    // Both ends on the plus strand so that neither is reverse complemented, keeping mismatch offsets comparable.
    Range.inclusive(0, 9).foreach { i =>
      val bases = ("A" * 10).updated(i, 'C')
      builder.addPair(name=f"t$i", start1=100, start2=200, strand1=Plus, strand2=Plus,
        bases1=bases, bases2=bases, attrs=Map(ConsensusTags.MolecularId -> "1"))
    }
    val recs = builder.toSeq

    val read1 = caller.consensusFromSamRecords(recs.filter(_.firstOfPair)).value
    val read2 = caller.consensusFromSamRecords(recs.filter(_.secondOfPair)).value

    read1.errors.count(_ > 0) shouldBe 3
    read2.errors shouldBe read1.errors
  }

  it should "mask bases with too low of a consensus quality" in {
    val bases = "GATTACA"
    val quals         = Array(10, 10, 10, 10, 10, 10, 5)
    val expectedQuals = Array(10, 10, 10, 10, 10, 10, 2).map(_.toByte)
    val caller    = cc(cco(errorRatePreUmi=PhredScore.MaxValue, minReads=1, minInputBaseQuality=2.toByte, minConsensusBaseQuality=10.toByte))
    val consensus = caller.consensusCall(Seq(src(bases, quals)))
    consensus.isDefined shouldBe true
    consensus.value.baseString shouldBe "GATTACN"
    consensus.value.quals shouldBe expectedQuals
  }

  it should "return None if there are not enough reads" in {
    cc(cco(minReads=1)).consensusCall(Seq.empty) shouldBe None
    cc(cco(minReads=2)).consensusCall(Seq(src("GATTACA", Array(20,20,20,20,20,20,20)))) shouldBe None
  }

  it should "throw an exception if the bases and qualities are of a different length" in {
    an[IllegalArgumentException] should be thrownBy cc().consensusCall(Seq(src("GATTACA", Array(20))))
    an[IllegalArgumentException] should be thrownBy cc().consensusCall(Seq(src("G", Array(20,20,20,20,20))))
  }

  it should "apply the pre-umi-error-rate when it has probability zero" in {
    val inputQuals = Seq(10, 10, 10, 10, 10, 10, 10)
    val source = src("GATTACA", inputQuals)
    val opts = cco(
      errorRatePreUmi             = PhredScore.MaxValue,
      errorRatePostUmi            = PhredScore.MaxValue,
      minConsensusBaseQuality     = PhredScore.MinValue,
      minReads                    = 1
    )

    cc(opts).consensusCall(Seq(source)) match {
      case None => fail()
      case Some(consensus) =>
        consensus.baseString shouldBe "GATTACA"
        consensus.quals shouldBe inputQuals.map(_.toByte)
    }
  }

  it should "apply the pre-umi-error-rate when it has probability greater than zero" in {
    val caller = cc(cco(
      errorRatePreUmi             = 10.toByte,
      errorRatePostUmi            = PhredScore.MaxValue,
      minConsensusBaseQuality     = PhredScore.MinValue,
      minReads                    = 1
    ))

    val inputQuals = Seq(10, 10, 10, 10, 10, 10, 10)
    val lnProbError = LogProbability.fromPhredScore(10)
    val outputQual  = PhredScore.fromLogProbability(LogProbability.probabilityOfErrorTwoTrials(lnProbError, lnProbError))
    val outputQuals = inputQuals.map(_ => outputQual)
    caller.consensusCall(Seq(src("GATTACA", inputQuals))) match {
      case None => fail()
      case Some(consensus) =>
        consensus.baseString shouldBe "GATTACA"
        consensus.quals      shouldBe outputQuals
    }
  }

  it should "apply the post-umi-error-rate when it has probability greater than zero" in {
    val caller = cc(cco(
      errorRatePreUmi             = PhredScore.MaxValue,
      errorRatePostUmi            = 10.toByte,
      minConsensusBaseQuality     = PhredScore.MinValue,
      minReads                    = 1
    ))

    val inputQuals = Seq(10, 10, 10, 10, 10, 10, 10)
    val lnProbError = LogProbability.fromPhredScore(10)
    val outputQual  = PhredScore.fromLogProbability(LogProbability.probabilityOfErrorTwoTrials(lnProbError, lnProbError))
    val outputQuals = inputQuals.map(_ => outputQual)

    caller.consensusCall(Seq(src("GATTACA", inputQuals))) match {
      case None => fail()
      case Some(consensus) =>
        consensus.baseString shouldBe "GATTACA"
        consensus.quals      shouldBe outputQuals
    }
  }

  it should "apply the minInputBaseQuality appropriately" in {
    val builder = new SamBuilder(readLength=7)
    builder.addFrag(start=100, bases="GATTACA", quals="5555555", attrs=Map("MI" -> "1")) // Q20
    builder.addFrag(start=100, bases="GATTACA", quals="???????", attrs=Map("MI" -> "1")) // Q30
    val opts = cco(
      errorRatePreUmi             = PhredScore.MaxValue,
      errorRatePostUmi            = PhredScore.MaxValue,
      minInputBaseQuality         = 30.toByte,
      minConsensusBaseQuality     = PhredScore.MinValue,
      minReads                    = 1
    )

    cc(opts).consensusFromSamRecords(builder.toSeq) match {
      case None => fail()
      case Some(consensus) =>
        consensus.baseString shouldBe "GATTACA"
        consensus.quals.foreach(q => q shouldBe 30.toByte)
    }
  }

  it should "produce a consensus with Ns with per-base zero depths when consensus base quality is too low due to masking input bases" in {
    // The base qualities for the first three read (Q20) are less than `minInputBaseQuality`, so the bases gets masked
    // (all Ns). Thus, only one read is used for consensus calling.  The resulting consensus base qualities are Q30
    // which is less than the minimum consensus base quality (Q40), so a consensus of all Ns is produced and consensus
    // depth is set to one for all bases.
    val builder = new SamBuilder(readLength=7)
    builder.addFrag(start=100, bases="GATTACA", quals="5555555", attrs=Map("MI" -> "1")) // Q20
    builder.addFrag(start=100, bases="GATTACA", quals="5555555", attrs=Map("MI" -> "1")) // Q20
    builder.addFrag(start=100, bases="GATTACA", quals="5555555", attrs=Map("MI" -> "1")) // Q20
    builder.addFrag(start=100, bases="CTAATGT", quals="???????", attrs=Map("MI" -> "1")) // Q30
    val opts = cco(
      errorRatePreUmi             = PhredScore.MaxValue,
      errorRatePostUmi            = PhredScore.MaxValue,
      minInputBaseQuality         = 30.toByte,
      minConsensusBaseQuality     = 40.toByte,
      minReads                    = 1
    )

    cc(opts).consensusFromSamRecords(builder.toSeq) match {
      case None => fail()
      case Some(consensus) =>
        consensus.baseString shouldBe "NNNNNNN"
        consensus.quals.foreach(q => q shouldBe 2.toByte)
        consensus.errors.foreach(d => d shouldBe 0)
        consensus.depths.foreach(d => d shouldBe 1)
    }
  }

  it should "should create two consensus for two UMI groups" in {
    val builder = new SamBuilder()
    builder.addFrag(name="READ1", start=1, attrs=Map(DefaultTag -> "GATTACA"), bases="A"*builder.readLength, quals="|"*builder.readLength)
    builder.addFrag(name="READ2", start=1, attrs=Map(DefaultTag -> "GATTACA"), bases="A"*builder.readLength, quals="|"*builder.readLength)
    builder.addFrag(name="READ3", start=1, attrs=Map(DefaultTag -> "ACATTAG"), bases="A"*builder.readLength, quals="|"*builder.readLength)
    builder.addFrag(name="READ4", start=1, attrs=Map(DefaultTag -> "ACATTAG"), bases="A"*builder.readLength, quals="|"*builder.readLength)

    val reader = builder.toSource
    val consensusCaller = cc(cco(minReads=1, errorRatePreUmi = PhredScore.MaxValue, errorRatePostUmi = PhredScore.MaxValue))
    val iterator = new ConsensusCallingIterator(reader.iterator, consensusCaller)

    iterator.hasNext shouldBe true
    val calls = iterator.toList
    iterator.hasNext shouldBe false
    calls should have size 2
    CloserUtil.close(reader)
  }

  it should "should create two consensus for a read pair" in {
    val len = 100
    val builder = new SamBuilder(readLength = len)
    builder.addPair(name="READ1", start1=1, start2=1000, bases1="A"*len, bases2="A"*len, quals1="|"*len, quals2="|"*len, attrs=Map(DefaultTag -> "GATTACA"))
    val reader = builder.toSource
    val consensusCaller = cc(cco(minReads = 1, errorRatePreUmi  = PhredScore.MaxValue, errorRatePostUmi = PhredScore.MaxValue))
    val iterator = new ConsensusCallingIterator(reader.iterator, consensusCaller)

    iterator.hasNext shouldBe true
    val calls = iterator.toList
    iterator.hasNext shouldBe false
    calls should have size 2
    calls.foreach { rec =>
      rec.paired shouldBe true
    }
    calls.head.firstOfPair shouldBe true
    calls.last.secondOfPair shouldBe true
    calls.head.name shouldBe calls.last.name
    CloserUtil.close(reader)
  }

  it should "should create four consensus for two read pairs with different group ids" in {
    val len     = 100
    val builder = new SamBuilder()
    builder.addPair("READ1", start1=1, start2=1000, bases1="A"*len, bases2="A"*len, quals1="|"*len, quals2="|"*len, attrs=Map(DefaultTag -> "GATTACA"))
    builder.addPair("READ2", start1=1, start2=1000, bases1="A"*len, bases2="A"*len, quals1="|"*len, quals2="|"*len, attrs=Map(DefaultTag -> "ACATTAG"))

    val reader = builder.toSource
    val consensusCaller = cc(cco(minReads=1, errorRatePreUmi  = PhredScore.MaxValue, errorRatePostUmi = PhredScore.MaxValue))
    val iterator = new ConsensusCallingIterator(reader.iterator, consensusCaller)

    iterator.hasNext shouldBe true
    val calls = iterator.toList
    iterator.hasNext shouldBe false
    calls should have size 4
    calls.foreach { rec =>
      rec.paired shouldBe true
    }
    calls.map(_.firstOfPair) should contain theSameElementsInOrderAs Seq(true, false, true, false)
    calls.map(_.secondOfPair) should contain theSameElementsInOrderAs Seq(false, true, false, true)
    calls(0).name shouldBe calls(1).name
    calls(2).name shouldBe calls(3).name
    calls(0).name should not be calls(2).name
    CloserUtil.close(reader)
  }

  it should "generate accurate per-read and per-base tags on the consensus reads" in {
    val builder = new SamBuilder(readLength=10)
    builder.addFrag("READ1", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))
    builder.addFrag("READ2", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))
    builder.addFrag("READ3", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))
    builder.addFrag("READ4", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "CCC-TTT"))

    // Monkey with one of the four reads
    builder.find(_.name == "READ2").foreach { r =>
      r.bases(5) = 'C'.toByte
      r.quals(7) = 5.toByte
    }

    val consensusCaller = cc(cco(minReads = 2, minInputBaseQuality = 20.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)
    consensuses.size shouldBe 1

    val consensus = consensuses.head
    consensus.bases.foreach(_ shouldBe 'A'.toByte)
    consensus[Array[Short]](ConsensusTags.PerBase.RawReadCount)  shouldBe Array[Short](4,4,4,4,4,4,4,3,4,4)
    consensus[Array[Short]](ConsensusTags.PerBase.RawReadErrors) shouldBe Array[Short](0,0,0,0,0,1,0,0,0,0)
    consensus[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 4
    consensus[Int](ConsensusTags.PerRead.MinRawReadCount)  shouldBe 3
    consensus[Float](ConsensusTags.PerRead.RawReadErrorRate) shouldBe (1 / 39.toFloat)
    consensus[String](DefaultTag) shouldBe "AAA"
    consensus[String](ConsensusTags.UmiBases) shouldBe "GAT-ACA"
  }

  it should "not generate per-base tags when turned off" in {
    val builder = new SamBuilder(readLength=10)
    builder.addFrag("READ1", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))
    builder.addFrag("READ2", start=1, bases="A"*builder.readLength, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))

    val caller = cc(options=cco(producePerBaseTags=false))
    val consensuses = caller.consensusReadsFromSamRecords(builder.toSeq)
    consensuses.size shouldBe 1

    val consensus = consensuses.head
    consensus.get[Array[Short]](ConsensusTags.PerBase.RawReadCount)  shouldBe None
    consensus.get[Array[Short]](ConsensusTags.PerBase.RawReadErrors) shouldBe None
    consensus[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 2
    consensus[Int](ConsensusTags.PerRead.MinRawReadCount)  shouldBe 2
    consensus[Float](ConsensusTags.PerRead.RawReadErrorRate) shouldBe 0.toFloat
    consensus[String](DefaultTag) shouldBe "AAA"
    consensus[String](ConsensusTags.UmiBases) shouldBe "GAT-ACA"
  }

  it should "calculate the # of errors relative to the most likely consensus call, even when the final call is an N" in {
    // NB: missing last base on the first read, which causes an N no-call, but errors should still be 1/3
    val call = cc(cco(minReads=4)).consensusCall(Seq(
      src("GATTACAN", Array(20,20,20,20,20,20,20,20)),
      src("GATTACAG", Array(20,20,20,20,20,20,20,20)),
      src("GATTACAG", Array(20,20,20,20,20,20,20,20)),
      src("GATTACAT", Array(20,20,20,20,20,20,20,20))
    )).value

    call.baseString shouldBe "GATTACAN"
    call.depths should contain theSameElementsInOrderAs Seq(4,4,4,4,4,4,4,3)
    call.errors should contain theSameElementsInOrderAs Seq(0,0,0,0,0,0,0,1)
  }

  "VanillaUmiConsensusCaller.filterToMostCommonAlignment" should "return all reads when all cigars are 50M" in {
    val srcs = (1 to 10).map { _ => src(cigar="50M") }
    val recs = cc().filterToMostCommonAlignment(srcs)
    recs should have size 10
  }

  it should "return all reads when all cigars are complicated but the same" in {
    val srcs = (1 to 10).map { _ => src(cigar="10M5D10M5I20M5S") }
    val recs = cc().filterToMostCommonAlignment(srcs)
    recs should have size 10
  }

  it should "return only the 50M reads (i.e. the most common alignment)" in {
    val buffer = Seq.newBuilder[SourceRead]
    (1 to  3).foreach { _ => buffer += src(cigar="25M1D25M") }
    (1 to 10).foreach { _ => buffer += src(cigar="50M") }
    (1 to  3).foreach { _ => buffer += src(cigar="25M2I23M") }

    val recs = cc().filterToMostCommonAlignment(buffer.result())
    recs should have size 10
    recs.map(_.cigar.toString()).distinct shouldBe Seq("50M")
  }

  it should "return only the reads with a single base deletion at base 25" in {
    val buffer = Seq.newBuilder[SourceRead]
    // These should all be returned
    (1 to  5).foreach { _ => buffer += src(cigar="25M1D25M") }
    (1 to  2).foreach { _ => buffer += src(cigar="5S20M1D25M") }
    (1 to  2).foreach { _ => buffer += src(cigar="5S20M1D20M5H") }
    (1 to  2).foreach { _ => buffer += src(cigar="25M1D20M5S") }

    // These should not be!
    (1 to  2).foreach { _ => buffer += src(cigar="25M2D25M") }
    (1 to  2).foreach { _ => buffer += src(cigar="25M1I24M") }
    (1 to  2).foreach { _ => buffer += src(cigar="20M1D5M1D25M") }

    val recs = cc().filterToMostCommonAlignment(buffer.result())
    recs should have size 11
    recs.map(_.cigar.toString()).distinct.sorted shouldBe Seq("25M1D25M", "5S20M1D25M", "5S20M1D20M5H", "25M1D20M5S").sorted
  }

  it should "return all the reads that are compatible with a 2 base deletion at base 25" in {
    val expected = Seq("25M2D75M", "25M2D65M", "25M2D50M5S", "25M", "24M", "10M").sorted
    val others   = Seq("30M", "25M1D25M", "25M4D25M").sorted
    val input    = (expected ++ others).map(c => src(cigar=c))
    val output   = cc().filterToMostCommonAlignment(input)
    output.map(_.cigar.toString()).sorted shouldBe expected
  }

  it should "return a single read if a single read was given" in {
    val srcs = Seq(src(cigar="50M"))
    val recs = cc().filterToMostCommonAlignment(srcs)
    recs should have size 1
  }

  it should "preserve input order regardless of read length" in {
    // Create reads with different lengths in a specific non-length-sorted order
    // Internal sorting by length would reorder these, but output should match input order
    val cigars = Seq("30M", "50M", "20M", "40M", "10M", "45M")
    val srcs = cigars.zipWithIndex.map { case (cigar, i) =>
      val len = Cigar(cigar).lengthOnQuery
      SourceRead(id=s"read$i", bases=("A"*len).getBytes, quals=Array.fill(len)(30.toByte), cigar=Cigar(cigar))
    }
    val recs = cc().filterToMostCommonAlignment(srcs)
    recs should have size 6
    recs.map(_.id) shouldBe Seq("read0", "read1", "read2", "read3", "read4", "read5")
  }

  it should "select deterministically when alignment groups have equal sizes" in {
    // Create two groups with equal sizes but different CIGARs
    // Group 1: 25M1D24M (2 reads)
    // Group 2: 50M (2 reads)
    // Tie-breaker compares element-by-element: 25M < 50M (by length), so 25M1D24M wins

    val cigars1 = Seq("25M1D24M", "25M1D24M", "50M", "50M")
    val cigars2 = Seq("50M", "50M", "25M1D24M", "25M1D24M")

    def makeReads(cigars: Seq[String]): Seq[SourceRead] = cigars.zipWithIndex.map { case (c, i) =>
      val cig = Cigar(c)
      val len = cig.lengthOnQuery
      SourceRead(id=s"read$i", bases=("A"*len).getBytes, quals=Array.fill(len)(30.toByte), cigar=cig)
    }

    val result1 = cc().filterToMostCommonAlignment(makeReads(cigars1))
    val result2 = cc().filterToMostCommonAlignment(makeReads(cigars2))

    // Both should select the same group (25M1D24M) regardless of input order
    result1.map(_.cigar.toString()).distinct shouldBe Seq("25M1D24M")
    result2.map(_.cigar.toString()).distinct shouldBe Seq("25M1D24M")
    result1 should have size 2
    result2 should have size 2
  }

  it should "break ties by operator type when element lengths are equal" in {
    // 25M1I24M vs 25M1D24M - same element lengths but I(ordinal=1) < D(ordinal=2)
    // So 25M1I24M should win
    val cigars1 = Seq("25M1I24M", "25M1I24M", "25M1D24M", "25M1D24M")
    val cigars2 = Seq("25M1D24M", "25M1D24M", "25M1I24M", "25M1I24M")

    def makeReads(cigars: Seq[String]): Seq[SourceRead] = cigars.zipWithIndex.map { case (c, i) =>
      val cig = Cigar(c)
      val len = cig.lengthOnQuery
      SourceRead(id=s"read$i", bases=("A"*len).getBytes, quals=Array.fill(len)(30.toByte), cigar=cig)
    }

    val result1 = cc().filterToMostCommonAlignment(makeReads(cigars1))
    val result2 = cc().filterToMostCommonAlignment(makeReads(cigars2))

    // Both should select 25M1I24M (I < D in operator ordering)
    result1.map(_.cigar.toString()).distinct shouldBe Seq("25M1I24M")
    result2.map(_.cigar.toString()).distinct shouldBe Seq("25M1I24M")
    result1 should have size 2
    result2 should have size 2
  }

  it should "break ties by number of elements when prefixes match" in {
    // 50M vs 40M1D9M - first element: 50M vs 40M, length 50 > 40, so 40M1D9M wins
    // This tests that we correctly compare by length first
    val cigars1 = Seq("50M", "50M", "40M1D9M", "40M1D9M")
    val cigars2 = Seq("40M1D9M", "40M1D9M", "50M", "50M")

    def makeReads(cigars: Seq[String]): Seq[SourceRead] = cigars.zipWithIndex.map { case (c, i) =>
      val cig = Cigar(c)
      val len = cig.lengthOnQuery
      SourceRead(id=s"read$i", bases=("A"*len).getBytes, quals=Array.fill(len)(30.toByte), cigar=cig)
    }

    val result1 = cc().filterToMostCommonAlignment(makeReads(cigars1))
    val result2 = cc().filterToMostCommonAlignment(makeReads(cigars2))

    // Both should select 40M1D9M (40 < 50 in first element length)
    result1.map(_.cigar.toString()).distinct shouldBe Seq("40M1D9M")
    result2.map(_.cigar.toString()).distinct shouldBe Seq("40M1D9M")
    result1 should have size 2
    result2 should have size 2
  }

  it should "select deterministically among three or more tied groups" in {
    // Three groups with equal sizes: 30M1D19M, 30M1I19M, 50M
    // Comparison: 30M1D19M vs 30M1I19M: first elem equal (30M), second elem 1D vs 1I, I(1) < D(2), so 30M1I19M < 30M1D19M
    // Comparison: 30M1I19M vs 50M: first elem 30M vs 50M, length 30 < 50, so 30M1I19M < 50M
    // Winner: 30M1I19M
    val cigars1 = Seq("30M1D19M", "30M1D19M", "30M1I19M", "30M1I19M", "50M", "50M")
    val cigars2 = Seq("50M", "50M", "30M1D19M", "30M1D19M", "30M1I19M", "30M1I19M")
    val cigars3 = Seq("30M1I19M", "50M", "30M1D19M", "30M1I19M", "50M", "30M1D19M")

    def makeReads(cigars: Seq[String]): Seq[SourceRead] = cigars.zipWithIndex.map { case (c, i) =>
      val cig = Cigar(c)
      val len = cig.lengthOnQuery
      SourceRead(id=s"read$i", bases=("A"*len).getBytes, quals=Array.fill(len)(30.toByte), cigar=cig)
    }

    val result1 = cc().filterToMostCommonAlignment(makeReads(cigars1))
    val result2 = cc().filterToMostCommonAlignment(makeReads(cigars2))
    val result3 = cc().filterToMostCommonAlignment(makeReads(cigars3))

    // All should select 30M1I19M (smallest by element-by-element comparison)
    result1.map(_.cigar.toString()).distinct shouldBe Seq("30M1I19M")
    result2.map(_.cigar.toString()).distinct shouldBe Seq("30M1I19M")
    result3.map(_.cigar.toString()).distinct shouldBe Seq("30M1I19M")
    result1 should have size 2
    result2 should have size 2
    result3 should have size 2
  }

  "VanillaConsensusCaller.toSourceRead" should "mask bases that are below the quality threshold" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="AAAAAAAAAA").map { r => r.quals = Array[Byte](2,30,19,21,18,20,0,30,2,30); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false).value

    source.baseString shouldBe "NANANANANA"
    source.quals      shouldBe Array[Byte](2,30,2,21,2,20,2,30,2,30)
  }

  it should "trim the source read when the end is low-quality so that there are no trailing no-calls" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="AAAAAAAAAA").map { r => r.quals = Array[Byte](30,30,30,30,30,30,2,2,2,2); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false).value

    source.baseString shouldBe "AAAAAA"
    source.quals      shouldBe Array[Byte](30,30,30,30,30,30)
  }

  it should "trim the source read when the end of the raw read is all Ns so that there are no trailing no-calls" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="AAAAAANNNN").map { r => r.quals = Array[Byte](30,30,30,30,30,30,30,30,30,30); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false).value

    source.baseString shouldBe "AAAAAA"
    source.quals      shouldBe Array[Byte](30,30,30,30,30,30)
  }

  it should "trim the source read when the end of the raw read is all Ns and the read is mapped to the negative strand" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, strand=Minus, cigar="4S1M1D5M", bases="NNNNAAAAAA").map { r => r.quals = Array[Byte](30,30,30,30,30,30,30,30,30,30); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false).value

    source.baseString shouldBe "TTTTTT" // cos revcomp'd
    source.quals      shouldBe Array[Byte](30,30,30,30,30,30)
    source.cigar.toString() shouldBe "5M1D1M"
  }

  it should "trim the source read when the read length is shorter than the insert size" in {
    val builder     = new SamBuilder(readLength=50)
    val Seq(r1, r2) = builder.addPair(start1=11, start2=1, strand1=Plus, strand2=Minus).map { r => r.bases = "A"*10 + "C"*30 + "G"*10; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    s1.baseString shouldBe "A"*10 + "C"*30 // the first ten bases should be trimmed
    s1.cigar.toString shouldBe "40M"
    s2.baseString shouldBe "C"*10 + "G"*30 // the last ten bases should be trimmed
    s2.cigar.toString shouldBe "40M"
  }

  it should "trim based on insert size in the presence of soft-clipping" in {
    val builder     = new SamBuilder(readLength=50)
    val Seq(r1, r2) = builder.addPair(start1=20, start2=20, strand1=Plus, strand2=Minus, cigar1="10S35M5S", cigar2="12S30M8S")
      .map { r => r.bases = "A"*2 + "C"*46 + "G"*2; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    s1.baseString shouldBe "A"*2 + "C"*46 // end of r1 is 60, whereas the end of r2 is 58, so trim 2bp off the end of r1
    s1.cigar.toString shouldBe "10S35M3S"
    s2.baseString shouldBe "C"*2 + "G"*46 // start of r1 is 10, whereas the start of r2 is 8, so trim 2bp off the start of r2
    s2.cigar.toString shouldBe "8S30M10S" // NB: cigar is reversed in toSourceRead
  }

  it should "not trim based on insert size in the presence of soft-clipping (-/+)" in {
    val builder     = new SamBuilder(readLength=142)
    val Seq(r1, r2) = builder.addPair(start1=545, start2=493, strand1=Minus, strand2=Plus, cigar1="47S72M23S", cigar2="46S96M")
      .map { r => r.bases = "A"*142; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    s1.baseString shouldBe "T"*142 // all the bases remain, no clipping
    s1.cigar.toString shouldBe "23S72M47S"  // NB: cigar is reversed in toSourceRead
    s2.baseString shouldBe "A"*142 // all the bases remain, no clipping
    s2.cigar.toString shouldBe "46S96M"
  }

  it should "not trim based on insert size in the presence of soft-clipping (+/-)" in {
    val builder     = new SamBuilder(readLength=142)
    val Seq(r1, r2) = builder.addPair(start2=545, start1=493, strand2=Minus, strand1=Plus, cigar2="47S72M23S", cigar1="46S96M")
      .map { r => r.bases = "A"*142; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    // for R2, the leading 47S in the alignment is trimmed because
    s1.baseString shouldBe "A"*142
    s1.cigar.toString shouldBe "46S96M"
    s2.baseString shouldBe "T"*142
    s2.cigar.toString shouldBe "23S72M47S"  // NB: cigar is reversed in toSourceRead
  }

  it should "not trim the source read based on insert size if the read is not an FR pair" in {
    val builder     = new SamBuilder(readLength=50)
    val Seq(r1, r2) = builder.addPair(start1=11, start2=1, strand1=Plus, strand2=Plus).map { r => r.bases = "A"*50; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    s1.baseString shouldBe "A"*50
    s1.cigar.toString shouldBe "50M"
    s2.baseString shouldBe "A"*50
    s2.cigar.toString shouldBe "50M"
  }

  it should "return None if the read is all low-quality or Ns" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="NANANANANA").map { r => r.quals = Array[Byte](30,2,30,2,30,2,30,2,30,2); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false)
    source shouldBe None
  }

  it should "apply phred-style quality trimming to the read in addition to masking" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="AGCACGACGT").map { r => r.quals = Array[Byte](30,30,30,2,5,2,3,20,2,6); r}.value
    val source  = cc().toSourceRead(rec, minBaseQuality=15.toByte, qualityTrim=true).value
    source.baseString shouldBe "AGC"
    source.quals should have length 3
    source.cigar.toString() shouldBe "3M"
    source.sam shouldBe Some(rec)
  }

  it should "not trim reads with an insert size shorter than the read length when there's an insertion in the middle" in {
    val builder = new SamBuilder(readLength=100)
    val Seq(r1, r2) = builder.addPair(
      start1=1, start2=1, strand1=Plus, strand2=Minus, cigar1="40M20I40M", cigar2="40M20I40M"
    ).map { r => r.bases = "A"*100; r }
    val s1          = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    val s2          = cc().toSourceRead(r2, minBaseQuality=2.toByte, qualityTrim=false).value

    s1.baseString shouldBe "A"*100
    s1.cigar.toString shouldBe "40M20I40M"
    s2.baseString shouldBe "T"*100
    s2.cigar.toString shouldBe "40M20I40M"
  }

  it should "trim the source read when the mate's end falls in a deletion of the read" in {
    // R1 is +/101-155 with a deletion at 131-135, and R2 is -/83-132, so R2's end falls in R1's deletion
    val builder     = new SamBuilder(readLength=50)
    val Seq(r1, r2) = builder.addPair(start1=101, start2=83, strand1=Plus, strand2=Minus, cigar1="30M5D20M", cigar2="50M")
    r1.bases = "A"*30 + "C"*20
    val s1 = cc().toSourceRead(r1, minBaseQuality=2.toByte, qualityTrim=false).value
    s1.baseString shouldBe "A"*30 // the 20 bases after the deletion lie past R2's end
    s1.cigar.toString shouldBe "30M"
  }

  it should "except when the reads do not have base qualities" in {
    val builder = new SamBuilder(readLength=10)
    val rec     = builder.addFrag(start=1, bases="AAAAAAAAAA").map(r => { r.quals = MissingQuals; r }).value
    an[IllegalArgumentException] should be thrownBy cc().toSourceRead(rec, minBaseQuality=20.toByte, qualityTrim=false)
  }

  "VanillaUmiConsensusCaller.consensusReadsFromSamRecords" should "add the mate cigar when not present before consensus calling" in {
    val builder = new SamBuilder(readLength=10)
    val Seq(r1, r2) = builder.addPair("READ1", start1=1, start2=100, attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "GAT-ACA"))

    // remove the mate cigar
    r1.remove("MC")
    r2.remove("MC")

    val consensusCaller = cc(cco(minReads = 1, minInputBaseQuality = 2.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)
    consensuses.length shouldBe 2
  }

  it should "only call the consensus UMI (RX) on filtered reads" in {
    val builder = new SamBuilder(readLength=10)

    // All UMI bases have disagreement across the reads, but due to filtering to the most common alignment, only
    // Read 1 and Read 3 are kept.  They disagree at the middle base.
    builder.addFrag("READ1", start=1, cigar="10M",    attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "TTT"))
    builder.addFrag("READ2", start=1, cigar="5M5D5M", attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "ATT"))
    builder.addFrag("READ3", start=1, cigar="10M",    attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "TAT"))
    builder.addFrag("READ2", start=1, cigar="4M2I4M", attrs=Map(DefaultTag -> "AAA", ConsensusTags.UmiBases -> "TTA"))

    val consensusCaller = cc(cco(minReads = 1, minInputBaseQuality = 2.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)
    consensuses.length shouldBe 1
    val consensus = consensuses.headOption.value
    consensus[String](ConsensusTags.UmiBases) shouldBe "TNT"
  }

  it should "tag consensus records with pre-selection raw template and record counts" in {
    val builder = new SamBuilder(readLength=10, baseQuality=30)

    builder.addPair("READ1", start1=1, start2=100, cigar1="10M",    cigar2="10M", attrs=Map(DefaultTag -> "AAA"))
    builder.addPair("READ2", start1=1, start2=100, cigar1="10M",    cigar2="10M", attrs=Map(DefaultTag -> "AAA"))
    builder.addPair("READ3", start1=1, start2=100, cigar1="5M1D5M", cigar2="10M", attrs=Map(DefaultTag -> "AAA"))

    val consensusCaller = cc(cco(minReads = 1, minInputBaseQuality = 2.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)

    consensuses should have size 2
    val r1 = consensuses.find(_.firstOfPair).value
    val r2 = consensuses.find(_.secondOfPair).value

    r1[Int](ConsensusTags.PerRead.RawTemplateCount) shouldBe 3
    r1[Int](ConsensusTags.PerRead.RawRecordCount)   shouldBe 6
    r1[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 2

    r2[Int](ConsensusTags.PerRead.RawTemplateCount) shouldBe 3
    r2[Int](ConsensusTags.PerRead.RawRecordCount)   shouldBe 6
    r2[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 3
  }

  it should "not reduce raw template and record counts when downsampling to --max-reads" in {
    val builder = new SamBuilder(readLength=10, baseQuality=30)

    // Six identical templates; maxReads=2 will downsample the consensus support to 2 per end.
    Range(0, 6).foreach { idx =>
      builder.addPair(s"READ$idx", start1=1, start2=100, cigar1="10M", cigar2="10M", attrs=Map(DefaultTag -> "AAA"))
    }

    val consensusCaller = cc(cco(minReads = 1, maxReads = 2, minInputBaseQuality = 2.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)

    consensuses should have size 2
    val r1 = consensuses.find(_.firstOfPair).value

    // Consensus depth is capped by --max-reads ...
    r1[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 2
    // ... but the raw family counts still describe the full input family.
    r1[Int](ConsensusTags.PerRead.RawTemplateCount) shouldBe 6
    r1[Int](ConsensusTags.PerRead.RawRecordCount)   shouldBe 12
  }

  it should "tag fragment consensus records with raw template and record counts" in {
    val builder = new SamBuilder(readLength=10, baseQuality=30)

    // Two clean fragments plus one carrying a minority deletion that is discarded by family selection.
    builder.addFrag(name="FRAG1", start=1, cigar="10M",    attrs=Map(DefaultTag -> "AAA"))
    builder.addFrag(name="FRAG2", start=1, cigar="10M",    attrs=Map(DefaultTag -> "AAA"))
    builder.addFrag(name="FRAG3", start=1, cigar="5M1D5M", attrs=Map(DefaultTag -> "AAA"))

    val consensusCaller = cc(cco(minReads = 1, minInputBaseQuality = 2.toByte))
    val consensuses = consensusCaller.consensusReadsFromSamRecords(builder.toSeq)

    consensuses should have size 1
    val frag = consensuses.head
    frag.paired shouldBe false

    // Fragments are one record per template, so both counts are 3 ...
    frag[Int](ConsensusTags.PerRead.RawTemplateCount) shouldBe 3
    frag[Int](ConsensusTags.PerRead.RawRecordCount)   shouldBe 3
    // ... and the discarded minority alignment is not deducted, unlike the consensus depth.
    frag[Int](ConsensusTags.PerRead.RawReadCount)     shouldBe 2
  }

  it should "not double-count rejected reads when both ends of a pair fail consensus calling (issue #1135)" in {
    val len = 10
    val builder = new SamBuilder(readLength=len)

    // 3 read pairs, all with the same UMI family.
    // Both R1 and R2 have all-N bases -> ZeroPostAfterTrimming -> both consensuses fail.
    // Bug: (None, None) case rejects all records again with OrphanConsensus,
    // causing totalFiltered (12) > totalReads (6) and negative raw_reads_used.
    for (i <- 1 to 3) {
      val Seq(r1, r2) = builder.addPair(
        name = s"READ$i",
        start1 = 1,
        start2 = 100,
        attrs = Map(DefaultTag -> "AAA")
      )
      r1.bases = Array.fill(len)('N'.toByte)
      r1.quals = Array.fill(len)(2.toByte)
      r2.bases = Array.fill(len)('N'.toByte)
      r2.quals = Array.fill(len)(2.toByte)
    }

    val caller = cc(cco(minReads = 2, minInputBaseQuality = 10.toByte))
    val consensuses = caller.consensusReadsFromSamRecords(builder.toSeq)

    consensuses shouldBe empty
    caller.totalReads shouldBe 6
    caller.totalFiltered shouldBe 6
  }

  it should "not double-count rejected reads when one end of a pair fails and the other has individual rejections (issue #1135)" in {
    val len = 10
    val builder = new SamBuilder(readLength=len)

    // 3 read pairs, same UMI family.
    // R1: all have all-N bases -> ZeroPostAfterTrimming -> R1 consensus fails (None)
    // R2: 2 have good quality, 1 has all-N -> R2 consensus succeeds from 2 reads (Some)
    // Bug: (None, Some) case rejects ALL R2 records as OrphanConsensus,
    // but the R2 read with all-N was already rejected with ZeroPostAfterTrimming.
    for (i <- 1 to 3) {
      val Seq(r1, r2) = builder.addPair(
        name = s"READ$i",
        start1 = 1,
        start2 = 100,
        attrs = Map(DefaultTag -> "AAA")
      )
      r1.bases = Array.fill(len)('N'.toByte)
      r1.quals = Array.fill(len)(2.toByte)

      if (i <= 2) {
        r2.bases = Array.fill(len)('A'.toByte)
        r2.quals = Array.fill(len)(30.toByte)
      } else {
        r2.bases = Array.fill(len)('N'.toByte)
        r2.quals = Array.fill(len)(2.toByte)
      }
    }

    val caller = cc(cco(minReads = 2, minInputBaseQuality = 10.toByte))
    val consensuses = caller.consensusReadsFromSamRecords(builder.toSeq)

    consensuses shouldBe empty
    caller.totalReads shouldBe 6
    // Before fix: 3 (R1 ZeroPostAfterTrimming) + 1 (R2 ZeroPostAfterTrimming) + 3 (R2 OrphanConsensus) = 7 > 6
    // After fix: 3 (R1 ZeroPostAfterTrimming) + 1 (R2 ZeroPostAfterTrimming) + 2 (R2 OrphanConsensus) = 6
    caller.totalFiltered shouldBe 6
  }

  "VanillaUmiConsensusRead.padded" should "pad reads to the left of the existing sequence" in {
    val bases = "AACCGGTT"
    val read = VanillaConsensusRead(
      id="test",
      bases=bases.getBytes,
      quals=Array.fill(bases.length)(45.toByte),
      depths=Array.fill(bases.length)(3.toShort),
      errors=Array.fill(bases.length)(1.toShort)
    )

    an[Exception] should be thrownBy read.padded(newLength=7, left=true)
    read.padded(newLength=8, left=true) shouldBe read

    val padded = read.padded(newLength=12, left=true)
    padded.baseString shouldBe s"nnnn${read.baseString}"
    padded.quals  shouldBe Array(2, 2, 2, 2, 45, 45, 45, 45, 45, 45, 45, 45)
    padded.depths shouldBe Array(0, 0, 0, 0, 3, 3, 3, 3, 3, 3, 3, 3)
    padded.errors shouldBe Array(0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1)

    val padded2 = read.padded(newLength=12, left=true, base='N'.toByte, qual=0)
    padded2.baseString shouldBe s"NNNN${read.baseString}"
    padded2.quals  shouldBe Array(0, 0, 0, 0, 45, 45, 45, 45, 45, 45, 45, 45)
    padded2.depths shouldBe Array(0, 0, 0, 0, 3, 3, 3, 3, 3, 3, 3, 3)
    padded2.errors shouldBe Array(0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1)
  }

  it should "pad reads to the right of the existing sequence" in {
    val bases = "AACCGGTT"
    val read = VanillaConsensusRead(
      id="test",
      bases=bases.getBytes,
      quals=Array.fill(bases.length)(45.toByte),
      depths=Array.fill(bases.length)(3.toShort),
      errors=Array.fill(bases.length)(1.toShort)
    )

    an[Exception] should be thrownBy read.padded(newLength=7, left=true)
    read.padded(newLength=8, left=false) shouldBe read

    val padded = read.padded(newLength=12, left=false)
    padded.baseString shouldBe s"${read.baseString}nnnn"
    padded.quals  shouldBe Array(45, 45, 45, 45, 45, 45, 45, 45, 2, 2, 2, 2)
    padded.depths shouldBe Array(3, 3, 3, 3, 3, 3, 3, 3, 0, 0, 0, 0)
    padded.errors shouldBe Array(1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0)

    val padded2 = read.padded(newLength=12, left=false, base='N'.toByte, qual=0)
    padded2.baseString shouldBe s"${read.baseString}NNNN"
    padded2.quals  shouldBe Array(45, 45, 45, 45, 45, 45, 45, 45, 0, 0, 0, 0)
    padded2.depths shouldBe Array(3, 3, 3, 3, 3, 3, 3, 3, 0, 0, 0, 0)
    padded2.errors shouldBe Array(1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0)
  }
}
