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

import com.fulcrumgenomics.FgBioDef.FilePath
import htsjdk.samtools.util.{CoordMath, OverlapDetector}

/** Convenience methods for [[Amplicon]] */
object Amplicon {
  /** Builds a [[htsjdk.samtools.util.OverlapDetector]] for the given amplicons. */
  def overlapDetector(amplicons: Iterator[Amplicon]): OverlapDetector[Amplicon] = {
    val detector = new OverlapDetector[Amplicon](0,0)
    amplicons.foreach(amp => detector.addLhs(amp, amp))
    detector
  }

  /** Builds a [[htsjdk.samtools.util.OverlapDetector]] for the given file of amplicons. */
  def overlapDetector(path: FilePath): OverlapDetector[Amplicon] = {
    Amplicon.overlapDetector(amplicons=Metric.iterator[Amplicon](path))
  }
}


// Developer note: the left/right start/end members are snakecase, which is the convention for  "Metric" files
// (originally required by [[TrimPrimers]]).  The are made private so that code that uses [[Amplicon]] uses the
// camel case instead (leftStart/leftEnd/rightStart/rightEnd).
/** A Locatable Amplicon class.
  *
  * Coordinates of -1 for both the start and end of a primer mark it as missing, and reads are never assigned to it.
  *
  * @param chrom the chromosome for the amplicon
  * @param left_start the 1-based start position of the left-most primer
  * @param left_end the 1-based end position inclusive of the left-most primer
  * @param right_start the 1-based start position of the right-most primer
  * @param right_end the 1-based end position inclusive of the right-most primer
  */
case class Amplicon
( chrom: String,
  private val left_start: Int,
  private val left_end: Int,
  private val right_start: Int,
  private val right_end: Int,
  private val id: Option[String] = None
) extends GenomicSpan with Metric {
  require((leftStart == -1) == (leftEnd == -1))
  require((rightStart == -1) == (rightEnd == -1))
  require(hasLeftPrimer || hasRightPrimer)
  require(!hasLeftPrimer || leftStart <= leftEnd, f"leftStart is > leftEnd: $this")
  require(!hasRightPrimer || rightStart <= rightEnd, f"rightStart is > rightEnd: $this")
  require(!hasLeftPrimer || !hasRightPrimer || leftStart <= rightStart, f"leftStart is > rightStart: $this")

  @inline final def leftStart: Int  = left_start
  @inline final def leftEnd: Int    = left_end
  @inline final def rightStart: Int = right_start
  @inline final def rightEnd: Int   = right_end
  @inline final def contig: String  = chrom
  @inline final def start: Int      = if (hasLeftPrimer) leftStart else rightStart
  @inline final def end: Int        = if (hasRightPrimer) rightEnd else leftEnd

  /** True if the amplicon has a left-most primer, false if it is missing (i.e. its coordinates are -1). */
  def hasLeftPrimer: Boolean      = leftStart != -1
  /** True if the amplicon has a right-most primer, false if it is missing (i.e. its coordinates are -1). */
  def hasRightPrimer: Boolean     = rightStart != -1
  /** The length of the left-most primer, or zero if it is missing. */
  def leftPrimerLength: Int       = if (!hasLeftPrimer) 0 else CoordMath.getLength(leftStart, leftEnd)
  /** The length of the right-most primer, or zero if it is missing. */
  def rightPrimerLength: Int      = if (!hasRightPrimer) 0 else CoordMath.getLength(rightStart, rightEnd)
  def longestPrimerLength: Int    = Math.max(leftPrimerLength, rightPrimerLength)
  def leftPrimerLocation: String  = f"$chrom:$leftStart-$leftEnd"
  def rightPrimerLocation: String = f"$chrom:$rightStart-$rightEnd"
  def ampliconLocation: String    = f"$chrom:$leftStart-$rightEnd"
  def identifier: String          = this.id.getOrElse(ampliconLocation)
}
