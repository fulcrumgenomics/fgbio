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
import com.fulcrumgenomics.alignment.{Cigar, CigarElem}
import com.fulcrumgenomics.bam.api.SamRecord
import enumeratum.EnumEntry
import htsjdk.samtools.util.CoordMath
import htsjdk.samtools.{SAMUtils, CigarOperator => Op}

import scala.collection.mutable.ArrayBuffer

/** The base trait for all clipping modes. */
sealed trait ClippingMode extends EnumEntry

/** An enumeration representing the various ways to clip bases within a read. */
object ClippingMode extends FgBioEnum[ClippingMode] {
  def values: scala.collection.immutable.IndexedSeq[ClippingMode] = findValues
  /** Soft-clip the read. */
  case object Soft extends ClippingMode
  /** Soft-clip the read and mask the bases and qualities. */
  case object SoftWithMask extends ClippingMode
  /** Hard-clip the read. */
  case object Hard extends ClippingMode
}

/**
  * Holds types and constants related to SamRecord clipping.
  */
object SamRecordClipper {

  /** The set of tags that should be invalidated if a read undergoes clipping. */
  val TagsToInvalidate: Seq[String] = Bams.AlignmentTags

  /** Tags whose values are not this read's per-base data, so they are not auto-clipped even when their length equals
    * the read's. Best-effort: an unlisted tag whose length matches the read's is still clipped. */
  val TagsNeverAutoClipped: Set[String] = Set(
    "RG", "LB", "PU", "PG", "CO", "MI",
    "BC", "QT", "RX", "QX", "OX", "BZ", "CB", "CR", "CY", "UB", "UR", "UY", "BX",
    "MC", "MD", "SA", "OA", "OC", "CG", "XA", "XB", "cs", "jM", "jI",
    "CC", "CT", "FS", "PT", "GX", "GN",
    "R2", "Q2",
    "FZ", "MM", "ML", "mv", "pi", "st", "fn"
  )

  private val NoCallBase = 'N'.toByte
  private val NoCallQual = 2.toByte
}


/**
  * Provides a suite of methods for clipping (soft- and hard-) bases from the beginnings
  * and ends of reads in various ways.  Cigar strings, bases, qualities and alignment
  * positions are all correctly adjusted post-clipping.
  *
  * Note that there are several "flavours" of method:
  *   - Ones that work on the start and end of the read in whatever orientation the read
  *     is in, vs. working on the 5' or 3' end of the read
  *   - Ones that attempt to clip an additional N bases beyond any clipping already
  *     provided (clip[Start|End|5PrimeEnd|3PrimeEnd]OfAlignment) and ones that
  *     attempt to make it so that the read has N bases clipped, including any existing
  *     clipping (clip[Start|End|5PrimeEnd|3PrimeEnd]OfRead)
  *
  * @param mode how should clipping be performed (hard, soft, soft with masking)
  * @param autoClipAttributes if true attributes that are the same length as the bases
  *                           and qualities be automatically clipped in the same way as
  *                           the bases and qualities, otherwise attributes are not
  *                           touched. Tags in [[SamRecordClipper.TagsNeverAutoClipped]]
  *                           are never clipped.
  */
class SamRecordClipper(val mode: ClippingMode, val autoClipAttributes: Boolean) {
  import SamRecordClipper._

  /**
    * Adds clipping of _at least_ numberOfBasesToClip to the start (left hand end)
    * of an alignment. If clipping already exists at the start of the read it is
    * preserved, and numberOfBasesToClip more clipping is added.
    *
    * If is unmapped or the numberOfBasesToClip is < 1 nothing is done.
    *
    * If the read has no more clippable bases than requested clipping, the read is
    * unmapped and its alignment tags (MD, NM, and UQ) are removed.
    *
    * If hard-clipping is requested and the read has existing soft-clipping at the start
    * it is converted to hard-clipping before adding further clipping.
    *
    * If soft-clipping-with-masking is requested and the read already contains soft
    * clipping at the start of the read, both the existing and new soft clipped bases
    * are masked.
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to clip beyond any clipping
    *                            already applied to the read
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clipStartOfAlignment(rec: SamRecord, numberOfBasesToClip: Int) : Int = {
    val numClippable = numberOfClippableBases(rec)
    if (rec.unmapped || numberOfBasesToClip < 1) {
      0
    }
    else if (numClippable <= numberOfBasesToClip) {
      SAMUtils.makeReadUnmapped(rec.asSam)
      cleanupClippedRecord(rec)
      numClippable
    }
    else {
      val oldElems = rec.cigar.elems
      val oldBases = rec.bases
      val oldQuals = rec.quals
      val (newElems, readBasesClipped, refBasesClipped, bases, quals) = clip(oldElems, numberOfBasesToClip, oldBases, oldQuals)
      rec.start = rec.start + refBasesClipped
      rec.cigar = Cigar(newElems)
      rec.bases = bases
      rec.quals = quals
      cleanupClippedRecord(rec)
      clipExtendedAttributes(rec, oldBases.length - rec.bases.length, fromStart=true)
      readBasesClipped
    }
  }

  /**
    * Adds clipping of _at least_ numberOfBasesToClip to the end (right hand end)
    * of an alignment. If clipping already exists at the end of the read it is
    * preserved, and numberOfBasesToClip more clipping is added.
    *
    * If is unmapped or the numberOfBasesToClip is < 1 nothing is done.
    *
    * If the read has no more clippable bases than requested clipping, the read is
    * unmapped and its alignment tags (MD, NM, and UQ) are removed.
    *
    * If hard-clipping is requested and the read has existing soft-clipping at the end
    * it is converted to hard-clipping before adding further clipping.
    *
    * If soft-clipping-with-masking is requested and the read already contains soft
    * clipping at the end of the read, both the existing and new soft clipped bases
    * are masked.
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to clip beyond any clipping
    *                            already applied to the read
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clipEndOfAlignment(rec: SamRecord, numberOfBasesToClip: Int) : Int = {
    val numClippable = numberOfClippableBases(rec)
    if (rec.unmapped || numberOfBasesToClip < 1) {
      0
    }
    else if (numClippable <= numberOfBasesToClip) {
      SAMUtils.makeReadUnmapped(rec.asSam)
      cleanupClippedRecord(rec)
      numClippable
    }
    else {
      val oldElems = rec.cigar.elems.reverse
      val oldBases = rec.bases.reverse
      val oldQuals = rec.quals.reverse
      val (newElems, readBasesClipped, _, bases, quals) = clip(oldElems, numberOfBasesToClip, oldBases, oldQuals)
      rec.cigar = Cigar(newElems.reverse)
      rec.bases = bases.reverse
      rec.quals = quals.reverse
      cleanupClippedRecord(rec)
      clipExtendedAttributes(rec, oldBases.length - rec.bases.length, fromStart=false)
      readBasesClipped
    }
  }

  /**
    * Attempts to clip an additional numberOfBasesToClip from the 5' end of the read. For
    * details see [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]] and
    * [[com.fulcrumgenomics.bam.SamRecordClipper.clipEndOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to be clipped
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clip5PrimeEndOfAlignment(rec: SamRecord, numberOfBasesToClip: Int): Int = {
    if (rec.negativeStrand) clipEndOfAlignment(rec, numberOfBasesToClip)
    else clipStartOfAlignment(rec, numberOfBasesToClip)
  }

  /**
    * Attempts to clip an additional numberOfBasesToClip from the 3' end of the read. For
    * details see [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]] and
    * [[com.fulcrumgenomics.bam.SamRecordClipper.clipEndOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to be clipped
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clip3PrimeEndOfAlignment(rec: SamRecord, numberOfBasesToClip: Int): Int = {
    if (rec.negativeStrand) clipStartOfAlignment(rec, numberOfBasesToClip)
    else clipEndOfAlignment(rec, numberOfBasesToClip)
  }

  /**
    * Ensures that there are at least clipLength bases clipped at the start (left-hand end)
    * of the read, _including_ any existing soft and hard clipping.  Calculates any
    * additional clipping and delegates to [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param clipLength the total amount of clipping desired, including any existing clipping
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clipStartOfRead(rec: SamRecord, clipLength: Int): Int = {
    val existingClipping = rec.cigar.takeWhile(_.operator.isClipping).map(_.length).sum
    if (clipLength > existingClipping) clipStartOfAlignment(rec, clipLength - existingClipping)
    else { upgradeClipping(rec, clipLength, fromStart=true); 0 }
  }

  /**
    * Ensures that there are at least clipLength bases clipped at the end (right-hand end)
    * of the read, _including_ any existing soft and hard clipping.  Calculates any
    * additional clipping and delegates to [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param clipLength the total amount of clipping desired, including any existing clipping
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clipEndOfRead(rec: SamRecord, clipLength: Int): Int = {
    val existingClipping = rec.cigar.reverseIterator.takeWhile(_.operator.isClipping).map(_.length).sum
    if (clipLength > existingClipping) clipEndOfAlignment(rec, clipLength - existingClipping)
    else { upgradeClipping(rec, clipLength, fromStart=false); 0 }
  }

  /**
    * Ensures that there are at least clipLength bases clipped at the 5' end
    * of the read, _including_ any existing soft and hard clipping.  Calculates any
    * additional clipping and delegates to [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to be clipped
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clip5PrimeEndOfRead(rec: SamRecord, numberOfBasesToClip: Int): Int = {
    if (rec.mapped && rec.negativeStrand) clipEndOfRead(rec, numberOfBasesToClip)
    else clipStartOfRead(rec, numberOfBasesToClip)
  }

  /**
    * Ensures that there are at least clipLength bases clipped at the 3' end
    * of the read, _including_ any existing soft and hard clipping.  Calculates any
    * additional clipping and delegates to [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfAlignment]].
    *
    * @param rec the record to be clipped
    * @param numberOfBasesToClip the number of additional bases to be clipped
    * @return the additional number bases clipped, not including bases already clipped
    */
  def clip3PrimeEndOfRead(rec: SamRecord, numberOfBasesToClip: Int): Int = {
    if (rec.mapped && rec.negativeStrand) clipStartOfRead(rec, numberOfBasesToClip)
    else clipEndOfRead(rec, numberOfBasesToClip)
  }

  /** Converts all clipping to the current mode.
    * Can convert:
    * 1. From [[ClippingMode.Soft]] to [[ClippingMode.SoftWithMask]]
    * 2. From [[ClippingMode.Soft]] to [[ClippingMode.Hard]]
    * 3. From [[ClippingMode.SoftWithMask]] to [[ClippingMode.Hard]]
    * In all other cases, clipping remains the same.
    *
    * Calculates any clipping required and delegates to [[com.fulcrumgenomics.bam.SamRecordClipper.clipStartOfRead]] and
    * [[com.fulcrumgenomics.bam.SamRecordClipper.clipEndOfRead]].
    * @param rec the record to be clipped
    * @return the number of bases converted at the start and end of the read respectively.  For [[ClippingMode.SoftWithMask]],
    *         any existing masked bases that would be converted will be counted.
    */
  def upgradeAllClipping(rec: SamRecord): (Int, Int) = {
    if (rec.unmapped || this.mode == ClippingMode.Soft) (0, 0) else {
      val numBasesClippedStart = {
        val clippingElems = rec.cigar.elems.takeWhile(_.operator.isClipping)
        val numSoft = clippingElems.filter(_.operator == Op.S).map(_.length).sum
        if (numSoft > 0) this.clipStartOfRead(rec, clippingElems.map(_.length).sum)
        numSoft
      }
      val numBasesClippedEnd = {
        val clippingElems = rec.cigar.reverseIterator.takeWhile(_.operator.isClipping).toSeq
        val numSoft       = clippingElems.filter(_.operator == Op.S).map(_.length).sum
        if (numSoft > 0) this.clipEndOfRead(rec, clippingElems.map(_.length).sum)
        numSoft
      }
      (numBasesClippedStart, numBasesClippedEnd)
    }
  }

  /** Clips overlapping read pairs, where both ends of the read pair are mapped to the same chromosome, and in FR orientation.
    *
    * If the reads do not overlap, or are not an FR pair, return (0, 0).
    *
    * Clips at the reference midpoint between the two reads.
    *
    * @param rec the read
    * @param mate the mate
    * @return the number of overlapping bases that were clipped on the record and mate respectively (3' end in sequencing order)
    */
  def clipOverlappingReads(rec: SamRecord, mate: SamRecord): (Int, Int) = {
    if (!SamRecord.isFrPair(rec, mate)) (0, 0)
    else if (!CoordMath.overlaps(rec.start, rec.end, mate.start, mate.end)) (0, 0) // do not overlap, don't clip
    else if (rec.negativeStrand) clipOverlappingReads(rec=mate, mate=rec).swap // don't forget to swap the results since we swapped inputs
    else {
      // Pick the mid point in the reference window between the 5' ends of the record and its mate.  The read ends at the
      // mid point, or if the mid point is in a deletion, the base prior to the deletion.  The mate ends at the mid
      // point, or if the mid point is in a deletion, the base after the deletion.
      val midPoint  = { // Need to ensure the midpoint between 5' ends actually occurs in the overlapped region
        val retval = (rec.start + mate.end) / 2
        if (retval > rec.end) rec.end // trim only the minus strand read
        else if (retval < mate.start) mate.start - 1 // trim only positive-strand read
        else retval
      }
      val readEnd   = {
        // The midpoint lies within the read's alignment unless the read has no reference-consuming bases (e.g. it is
        // entirely soft-clipped or inserted after 5' clipping), in which case its end precedes its start and the
        // midpoint is its end.  Such a read is clipped entirely, as is one whose midpoint falls in a deletion or skip
        // at the start of its alignment (no read base precedes the midpoint).
        if (midPoint < rec.start) 0
        else rec.readPosAtReferencePos(pos=midPoint, returnPriorBaseIfDeleted=true, returnPriorBaseIfSkipped=true).getOrElse(0)
      }
      val mateStart = {
        // When the 5' ends coincide (rec.start == mate.end) the midpoint is the mate's last aligned base, so no mate
        // base lies after it.  The mate then "starts" one past its last base, so that all of its bases are clipped.
        if (midPoint >= mate.end) mate.cigar.lengthOnQuery + 1
        else { // NB: midPoint + 1 lies within the mate's alignment here, but may fall in a deletion
          val pos = midPoint + 1
          mate.readPosAtReferencePos(pos=pos)
            .orElse(mate.readPosAtReferencePos(pos=pos, returnPriorBaseIfDeleted=true, returnPriorBaseIfSkipped=true).map(_ + 1))
            .getOrElse(1)
        }
      }
      // NB: use the length from the cigar, since the read may not have bases
      val numOverlappingBasesRead = this.clip3PrimeEndOfRead(rec, rec.cigar.trailingHardClippedBases + rec.cigar.lengthOnQuery - readEnd)
      val numOverlappingBasesMate = this.clip3PrimeEndOfRead(mate, mate.cigar.leadingHardClippedBases + mateStart - 1)
      (numOverlappingBasesRead, numOverlappingBasesMate)
    }
  }

  /** Returns the number of query bases at the 3' end of a record that extend past the 3' end of its mate, for FR pairs,
    * and zero otherwise.
    *
    * The two reads of an FR pair sequence the same insert from opposite ends, so beyond the last reference position
    * that both alignments cover they must have sequenced the same number of insert bases.  Any query bases a record has
    * beyond that count are read-through past the end of the insert (i.e. into the adapter).  Both counts are taken in
    * query space so that an indel near the end of either alignment does not skew the comparison; the shared reference
    * position is used only as the landmark from which to count.  Soft-clipped bases are counted, since they are query
    * bases that may still belong to the insert; hard-clipped bases are not, since they are not present in the record.
    *
    * When the two alignments share no reference position there is no landmark to count from, and the record's
    * soft-clipped bases are instead projected against the mate's un-soft-clipped far end, one query base per reference
    * base.  Two reads can still have read through into the adapter here, since a short insert read from both ends
    * leaves the alignments disjoint whenever each stops short of the other's, e.g. due to soft-clipping at a variant.
    * The projection agrees with the query-space count as the shared span shrinks to a single reference position,
    * provided the soft-clipped sequence between the alignments has no indel. An indel in that sequence is absent from
    * both CIGARs: an insertion can cause over-clipping and a deletion under-clipping by the indel's length, including
    * clipping reads that did not read through. The alignments alone cannot resolve this ambiguity; the projection is
    * an estimate, not a reconstruction of the insert sequence.
    *
    * Whether `rec` is in an FR pair is determined from `rec` alone (see `SamRecord.isFrPair`), and the mate's alignment
    * is supplied by the caller (e.g. from the MC tag), so the two can disagree.  A record whose 3' end points away from
    * a mate alignment it does not overlap (a positive strand record entirely to the right of the mate, or a negative
    * strand record entirely to its left) describes an outward-facing template rather than read-through, so zero is
    * returned.  When both records are available, use [[clipExtendingPastMateEnds]] instead.
    *
    * @param rec the record to examine
    * @param mateStart the alignment start of the mate
    * @param mateCigar the cigar of the mate
    * @return the number of query bases to clip from the 3' end of the record (in sequencing order)
    */
  def numBasesExtendingPastMate(rec: SamRecord, mateStart: Int, mateCigar: Cigar): Int = {
    val mateEnd           = mateStart + mateCigar.lengthOnTarget - 1
    val facesAwayFromMate = (rec.positiveStrand && rec.start > mateEnd) || (rec.negativeStrand && rec.end < mateStart)
    if (!rec.isFrPair || facesAwayFromMate) 0 else numBasesExtendingPastMateOfFrPair(rec, mateStart, mateCigar)
  }

  /** As [[numBasesExtendingPastMate]], but the caller has already established that `rec` and its mate are an FR pair,
    * for example before other clipping moved the reads' 5' ends past each other.  Records whose 3' ends point away from
    * the mate are therefore not exempt here, and are counted by [[numBasesPastMateUnSoftClippedBoundary]].
    */
  private def numBasesExtendingPastMateOfFrPair(rec: SamRecord, mateStart: Int, mateCigar: Cigar): Int = {
    val mateEnd      = mateStart + mateCigar.lengthOnTarget - 1
    val overlapStart = Math.max(rec.start, mateStart)
    val overlapEnd   = Math.min(rec.end, mateEnd)
    if (overlapEnd < overlapStart) {
      numBasesPastMateUnSoftClippedBoundary(
        rec                    = rec,
        mateUnSoftClippedStart = mateStart - mateCigar.leadingSoftClippedBases,
        mateUnSoftClippedEnd   = mateEnd + mateCigar.trailingSoftClippedBases
      )
    }
    else if (rec.positiveStrand) {
      // The 3' end of a positive strand record is its right-hand end, so count from the last shared position
      val recBases  = numQueryBasesAfter(start=rec.start, cigar=rec.cigar, refPos=overlapEnd)
      val mateBases = numQueryBasesAfter(start=mateStart, cigar=mateCigar, refPos=overlapEnd)
      Math.max(0, recBases - mateBases)
    }
    else {
      // The 3' end of a negative strand record is its left-hand end, so count from the first shared position
      val recBases  = numQueryBasesBefore(start=rec.start, cigar=rec.cigar, refPos=overlapStart)
      val mateBases = numQueryBasesBefore(start=mateStart, cigar=mateCigar, refPos=overlapStart)
      Math.max(0, recBases - mateBases)
    }
  }

  /** Returns the number of bases of an FR read that lie past its mate's un-soft-clipped boundary, for a read whose
    * alignment shares no reference position with its mate's.  A positive strand read extends past its mate for every
    * base after the mate's un-soft-clipped end, and a negative strand read for every base before the mate's
    * un-soft-clipped start. This projection assumes no indel in the soft-clipped sequence between alignments;
    * see [[numBasesExtendingPastMate]] for the resulting over- and under-clipping limitation.
    *
    * @param rec the record to examine
    * @param mateUnSoftClippedStart the smallest mapped genomic coordinate of the mate considering *ONLY* soft-clipping
    * @param mateUnSoftClippedEnd the largest mapped genomic coordinate of the mate considering *ONLY* soft-clipping
    */
  private def numBasesPastMateUnSoftClippedBoundary(rec: SamRecord, mateUnSoftClippedStart: Int, mateUnSoftClippedEnd: Int): Int = {
    // Fixed 5' clipping can move the reads' 5' ends past each other. Count the whole read on either strand when
    // its alignment lies entirely past the mate's un-soft-clipped boundary.
    if (rec.positiveStrand && mateUnSoftClippedEnd < rec.start) rec.cigar.lengthOnQuery
    else if (rec.negativeStrand && mateUnSoftClippedStart > rec.end) rec.cigar.lengthOnQuery
    else {
      // Walk the read's bases (excluding hard-clipped bases) in reference order, placing soft-clipped bases at the
      // reference positions they would occupy if aligned, and an inserted base just after the reference base it follows
      var basesBefore = 0 // the number of read bases placed before the mate's start
      var basesAfter  = 0 // the number of read bases placed after the mate's end
      var refPos      = rec.start - rec.cigar.leadingSoftClippedBases // the reference position of the next base
      rec.cigar.foreach { elem =>
        elem.operator match {
          case Op.HARD_CLIP => ()
          case Op.INSERTION =>
            // Inserted bases lie between `refPos - 1` and `refPos`
            if (refPos - 1 < mateUnSoftClippedStart) basesBefore += elem.length
            if (refPos - 1 >= mateUnSoftClippedEnd) basesAfter  += elem.length
          case op if op.consumesReadBases() => // aligned or soft-clipped bases
            val (first, last) = (refPos, refPos + elem.length - 1)
            basesBefore += Math.max(0, Math.min(last, mateUnSoftClippedStart - 1) - first + 1)
            basesAfter  += Math.max(0, last - Math.max(first, mateUnSoftClippedEnd + 1) + 1)
            refPos += elem.length
          case op =>
            if (op.consumesReferenceBases()) refPos += elem.length
        }
      }
      if (rec.positiveStrand) basesAfter else basesBefore
    }
  }

  /** Returns the number of query bases in an alignment that lie to the right of the given reference position.
    *
    * Inserted and soft-clipped bases are counted when they follow the last query base at or before the given position.
    * If the position falls within a deletion or skipped region then no query base is at the position, and every query
    * base after the gap is counted.  Hard-clipped bases are never counted since they are not present in the record.
    *
    * @param start the alignment start
    * @param cigar the cigar of the alignment
    * @param refPos the reference position, which must fall within the aligned span of the alignment
    */
  private def numQueryBasesAfter(start: Int, cigar: Cigar, refPos: Int): Int = {
    require(start <= refPos && refPos <= start + cigar.lengthOnTarget - 1,
      s"Reference position $refPos is outside the aligned span of $cigar at $start.")
    var numAtOrBefore = 0
    var refCur        = start
    var done          = false
    val iter          = cigar.iterator
    while (!done && iter.hasNext) {
      val elem = iter.next()
      if (elem.operator.consumesReferenceBases()) {
        val refLast = refCur + elem.length - 1
        if (refLast <= refPos) { numAtOrBefore += elem.lengthOnQuery; refCur = refLast + 1 }
        else { // the position falls within this element; count only the query bases up to and including it
          if (elem.operator.consumesReadBases()) numAtOrBefore += refPos - refCur + 1
          done = true
        }
      }
      else if (refCur > refPos) done = true // the element lies to the right of the position
      else numAtOrBefore += elem.lengthOnQuery
    }
    cigar.lengthOnQuery - numAtOrBefore
  }

  /** Returns the number of query bases in an alignment that lie to the left of the given reference position.
    *
    * Inserted and soft-clipped bases are counted when they precede the first query base at or after the given position.
    * If the position falls within a deletion or skipped region then no query base is at the position, and every query
    * base before the gap is counted.  Hard-clipped bases are never counted since they are not present in the record.
    *
    * @param start the alignment start
    * @param cigar the cigar of the alignment
    * @param refPos the reference position, which must fall within the aligned span of the alignment
    */
  private def numQueryBasesBefore(start: Int, cigar: Cigar, refPos: Int): Int = {
    require(start <= refPos && refPos <= start + cigar.lengthOnTarget - 1,
      s"Reference position $refPos is outside the aligned span of $cigar at $start.")
    var numBefore = 0
    var refCur    = start
    var done      = false
    val iter      = cigar.iterator
    while (!done && iter.hasNext) {
      val elem = iter.next()
      if (elem.operator.consumesReferenceBases()) {
        val refLast = refCur + elem.length - 1
        if (refLast < refPos) { numBefore += elem.lengthOnQuery; refCur = refLast + 1 }
        else { // the position falls within this element; count only the query bases strictly before it
          if (elem.operator.consumesReadBases()) numBefore += refPos - refCur
          done = true
        }
      }
      else numBefore += elem.lengthOnQuery // refCur is always <= refPos here, so the element lies to the left
    }
    numBefore
  }

  /** Clips the reads in FR read pairs whose alignments extend beyond the far end of their mate's alignment.
    *
    * @param rec the read
    * @param mate the mate
    * @return the additional number of bases clipped (3' end in sequencing order) for the read and mate respectively
    */
  def clipExtendingPastMateEnds(rec: SamRecord, mate: SamRecord): (Int, Int) = {
    if (SamRecord.isFrPair(rec, mate)) clipExtendingPastMateEndsOfFrPair(rec, mate) else (0, 0)
  }

  /** As [[clipExtendingPastMateEnds]], but the caller has already established that the reads are an FR pair, for
    * example before other clipping changed their alignments.  Nothing is clipped if either read is unmapped.
    *
    * @param rec the read
    * @param mate the mate
    * @return the additional number of bases clipped (3' end in sequencing order) for the read and mate respectively
    */
  def clipExtendingPastMateEndsOfFrPair(rec: SamRecord, mate: SamRecord): (Int, Int) = {
    if (rec.unmapped || mate.unmapped) (0, 0) else {
      // Count both reads' bases before clipping either, so that the result does not depend on which read is clipped
      // first (e.g. clipping may unmap the first read)
      val numBasesRec  = numBasesExtendingPastMateOfFrPair(rec=rec, mateStart=mate.start, mateCigar=mate.cigar)
      val numBasesMate = numBasesExtendingPastMateOfFrPair(rec=mate, mateStart=rec.start, mateCigar=rec.cigar)
      (clipExtendingPastMateEnd(rec, numBasesRec), clipExtendingPastMateEnd(mate, numBasesMate))
    }
  }

  /** Clips the given number of bases from the 3' end of a read in an FR pair whose alignment extends beyond the far end
    * of its mate's alignment.
    *
    * @param rec the record to clip
    * @param numBases the number of bases still in the record (i.e. excluding hard-clipped bases) to clip from its 3' end
    * @return the additional number of bases clipped (3' end in sequencing order)
    */
  private def clipExtendingPastMateEnd(rec: SamRecord, numBases: Int): Int = {
    // NB: clipEndOfRead and clipStartOfRead take the total clipping including any existing hard clipping, whereas
    // `numBases` counts only the bases still in the read
    if (numBases == 0) 0 else {
      if (rec.positiveStrand) this.clipEndOfRead(rec, rec.cigar.trailingHardClippedBases + numBases)
      else this.clipStartOfRead(rec, rec.cigar.leadingHardClippedBases + numBases)
    }
  }

  /** Computes the number of bases that are available to be clipped in a mapped SamRecord. */
  private def numberOfClippableBases(rec: SamRecord): Int = {
    rec.cigar.filter(e => e.operator.isAlignment || e.operator == Op.INSERTION).map(_.length).sum
  }

  /**
    * Private method that is the workhorse of all the clipping methods. _Always_ works at the start of
    * the Cigar/bases/quals, and _always_ attempts to clip >= numberOfBasesToClip.
    *
    * @param originalElems the elements in the cigar string to be clipped
    * @param numberOfBasesToClip the number of bases to attempt to clip
    * @param bases the array of bases for the read to be clipped
    * @param quals the array of quality scores for the read to be clipped
    * @return a tuple of (newCigarElems, readBasesClipped, refBasesClipped, newBases, newQuals)
    */
  private def clip(originalElems: Seq[CigarElem],
                   numberOfBasesToClip: Int,
                   bases: Array[Byte],
                   quals: Array[Byte]): (IndexedSeq[CigarElem], Int, Int, Array[Byte], Array[Byte]) = {

    if (originalElems.exists(_.operator == Op.PADDING)) throw new IllegalArgumentException("Can't handle reads with padding.")

    val existingHardClip = originalElems.takeWhile(_.operator == Op.HARD_CLIP).map(_.length).sum
    val existingSoftClip = originalElems.dropWhile(_.operator == Op.HARD_CLIP).takeWhile(_.operator == Op.SOFT_CLIP).map(_.length).sum
    val postClipElems = originalElems.dropWhile(e => e.operator == Op.HARD_CLIP || e.operator == Op.SOFT_CLIP).iterator.bufferBetter
    var readBasesClipped = 0
    var refBasesClipped  = 0
    val newElems = ArrayBuffer[CigarElem]()

    // The loop skips over all operators that are getting turned into clipping, while keeping track of
    // how many reference bases and how many read bases are skipped over.  If the clipping point falls
    // between existing operators then the `newElems` buffer is empty at the end of the while loop. If
    // the clip point falls within:
    //    a) a match/mismatch operator then the operator is split and the remainder added to the buffer
    //    b) an insertion: the remainder of the insertion is also clipped
    // If the operator immediately after the clip is a deletion, it is also discarded.
    //
    // At the end of the while loop newElems is either:
    //   a) Empty
    //   b) Contains a single element which is the remainder of an element that had to be split
    while (readBasesClipped < numberOfBasesToClip ||
      (readBasesClipped == numberOfBasesToClip && newElems.isEmpty && postClipElems.hasNext && postClipElems.head.operator == Op.DELETION)) {
      val elem = postClipElems.next()
      val op   = elem.operator
      val len  = elem.length

      if (op.consumesReadBases() && len > (numberOfBasesToClip - readBasesClipped)) {
        op match {
          case Op.INSERTION => readBasesClipped += len
          case _ =>
            val remainingClip = numberOfBasesToClip - readBasesClipped
            val remainingLength = len - remainingClip
            readBasesClipped += remainingClip
            refBasesClipped  += remainingClip
            newElems += CigarElem(op, remainingLength)
        }
      }
      else {
        if (op.consumesReadBases()) readBasesClipped     += len
        if (op.consumesReferenceBases()) refBasesClipped += len
      }
    }

    // Add the remainder of the post-clipping elements that haven't been turned into clips
    newElems ++= postClipElems

    // Prepend the appropriate clipping elements & fix up the read
    if (mode == ClippingMode.Hard) {
      val addedHardClip = existingSoftClip + readBasesClipped
      val totalHardClip = existingHardClip + addedHardClip
      newElems.prepend(CigarElem(Op.HARD_CLIP, totalHardClip))
      (newElems.toIndexedSeq, readBasesClipped, refBasesClipped, bases.drop(addedHardClip), quals.drop(addedHardClip))
    }
    else {
      val addedSoftClip = readBasesClipped
      val totalSoftClip = existingSoftClip + addedSoftClip
      newElems.prepend(CigarElem(Op.SOFT_CLIP, totalSoftClip))
      if (existingHardClip > 0) newElems.prepend(CigarElem(Op.HARD_CLIP, existingHardClip))
      if (mode == ClippingMode.SoftWithMask) hardMaskStartOfRead(bases, quals, totalSoftClip)
      (newElems.toIndexedSeq, readBasesClipped, refBasesClipped, bases, quals)
    }
  }

  /** Hard masks (to N) a number of bases starting from the start of the read.  The bases and/or qualities may be empty,
    * if they are absent from the read, in which case they are left empty. */
  private def hardMaskStartOfRead(bases: Array[Byte], quals: Array[Byte], maskBases: Int): Unit = {
    if (bases.nonEmpty) forloop (from=0, until=maskBases) { i => bases(i) = NoCallBase }
    if (quals.nonEmpty) forloop (from=0, until=maskBases) { i => quals(i) = NoCallQual }
  }

  /** Clips extended attributes that are the same length as the bases were prior to clipping. */
  protected def clipExtendedAttributes(rec: SamRecord, remove: Int, fromStart: Boolean): Unit = {
    if (mode == ClippingMode.Hard && remove > 0 && autoClipAttributes) {
      val newLength = rec.length
      val oldLength = newLength + remove
      rec.attributes.foreach {
        case (tag, _) if TagsNeverAutoClipped.contains(tag) => ()
        case (tag, s: String)   if s.length == oldLength => rec(tag) = if (fromStart) s.drop(remove) else s.take(newLength)
        case (tag, a: Array[_]) if a.length == oldLength => rec(tag) = if (fromStart) a.drop(remove) else a.take(newLength)
        case _  => ()
      }
    }
  }

  /**
    * Ensures sufficient masking or hard clipping exists on reads that may have soft-clipping. The read will
    * only be altered if:
    *   1. ClippingMode is Hard or SoftWithMask
    *   2. The read is already clipped at the appropriate end
    *   3. Soft-clipping exist within the first `length` bases of the appropriate end
    *
    * If all of those conditions are met, the soft-clipping will be upgraded to masking or hard clipping
    * up until length bases are clipped or masked. E.g. if the incoming cigar is `10H10S80M` and `length` is
    * 15, the resulting cigar will be `15H5S80M`.
    */
  protected def upgradeClipping(rec: SamRecord, length: Int, fromStart: Boolean): Unit = if (mode != ClippingMode.Soft && length > 0) {
    def iter = if (fromStart) rec.cigar.iterator else rec.cigar.reverseIterator
    val hardClipped = iter.takeWhile(_.operator == Op.H).map(_.length).sum
    val softClipped = iter.dropWhile(_.operator == Op.H).takeWhile(_.operator == Op.S).map(_.length).sum

    // If the requested length isn't all hard-clipped, and some of it's soft-clipped, then do the thing!
    if (hardClipped < length && softClipped > 0) {
      val lengthToUpgrade = math.min(softClipped, length - hardClipped)
      val oldLength       = rec.length
      var (elems, bases, quals) = {
        if (fromStart) (rec.cigar.coalesce.elems, rec.bases, rec.quals)
        else (rec.cigar.coalesce.elems.reverse, rec.bases.reverse, rec.quals.reverse)
      }

      mode match {
        case ClippingMode.Soft =>
          unreachable("Should never reach here when mode == Soft")
        case ClippingMode.SoftWithMask =>
          hardMaskStartOfRead(bases, quals, lengthToUpgrade)
        case ClippingMode.Hard =>
          bases = bases.drop(lengthToUpgrade)
          quals = quals.drop(lengthToUpgrade)
          val newElems = IndexedSeq.newBuilder[CigarElem]

          elems match {
            case CigarElem(Op.H, h) +: CigarElem(Op.S, s) +: remaining =>
              newElems += CigarElem(Op.H, h+lengthToUpgrade)
              if (s > lengthToUpgrade) newElems += CigarElem(Op.S, s-lengthToUpgrade)
              newElems ++= remaining
            case CigarElem(Op.S, s) +: remaining =>
              newElems += CigarElem(Op.H, lengthToUpgrade)
              if (s > lengthToUpgrade) newElems += CigarElem(Op.S, s-lengthToUpgrade)
              newElems ++= remaining
            case es =>
              unreachable(s"Cigar $es doesn't contain soft clipping at the start")
          }

          elems = newElems.result()
      }

      if (fromStart) {
        rec.cigar = Cigar(elems)
        rec.bases = bases
        rec.quals = quals
      }
      else {
        rec.cigar = Cigar(elems.reverse)
        rec.bases = bases.reverse
        rec.quals = quals.reverse
      }

      // NB: no bases are removed if the read has none, in which case the attributes must not be clipped either
      clipExtendedAttributes(rec, oldLength - rec.length, fromStart=fromStart)
    }
  }

  /** Invalidates the set of tags that cannot be trusted if clipping is applied to a read. */
  protected def cleanupClippedRecord(rec: SamRecord): Unit = TagsToInvalidate.foreach(tag => rec(tag) = null)
}
