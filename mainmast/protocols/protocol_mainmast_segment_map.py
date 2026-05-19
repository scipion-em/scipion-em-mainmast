# **************************************************************************
# *
# * Authors:     David Herreros Calero (dherreros@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************


import os, glob
import numpy as np

from pwem.protocols import EMProtocol
from pyworkflow.protocol import params
from pwem.emlib.image import ImageHandler
from pwem.objects import Volume

from mainmast import Plugin as Mainmast
from phenix import Plugin as Phenix


class ProtMainMastSegmentMap(EMProtocol):
    #URL Not found
    """
    Segments a three-dimensional density map into multiple structural regions
    using the MainMast framework. The protocol identifies distinct areas within
    a density volume based on symmetry information and density thresholds,
    enabling the separation of complex structures into biologically meaningful
    components for further interpretation and analysis. More info:
    http://kiharalab.org/mainmast_seg/index.html

    AI Generated:

    Segment Map (ProtMainMastSegmentMap) - User Manual
        Overview

        The Segment Map protocol divides a three-dimensional density map into
        distinct regions that can be analyzed independently. Its primary goal
        is to identify coherent structural components within a density volume,
        helping researchers interpret complex assemblies, isolate subunits, and
        simplify downstream modeling and structural analysis tasks.

        In cryo-EM and structural biology workflows, segmentation is often a
        critical intermediate step between map reconstruction and atomic model
        building. Large macromolecular assemblies frequently contain multiple
        domains, chains, or subcomplexes that are easier to study when treated
        as separate regions. By partitioning the density map into meaningful
        segments, the protocol facilitates focused analysis and interpretation.

        Inputs and General Workflow

        The protocol requires a density map together with information about its
        symmetry and an appropriate density threshold. The symmetry describes
        the expected organization of the biological assembly and helps guide
        the identification of repeating structural regions. The threshold
        defines which density values are considered significant and therefore
        included in the segmentation process.

        A successful segmentation generally depends on the quality of the input
        map. Well-resolved maps with clearly defined density boundaries tend to
        produce more reliable and biologically interpretable regions. Maps with
        excessive noise or poorly defined structural features may require
        careful threshold adjustment before meaningful segmentation can be
        achieved.

        Role of Symmetry Information

        Symmetry information is particularly important when working with
        oligomeric complexes, viral capsids, or assemblies containing repeated
        structural motifs. By incorporating the expected symmetry of the map,
        the protocol can better distinguish biologically relevant regions and
        avoid inconsistent segmentation across equivalent structural units.

        The chosen symmetry should accurately reflect the underlying biological
        assembly. Incorrect symmetry assignments may lead to fragmented,
        merged, or otherwise misleading segmentation results.

        Density Threshold Selection

        The density threshold determines which portions of the map contribute
        to the segmentation. Lower thresholds include more density and may
        capture weak structural features, but they can also introduce noise and
        unwanted connections between regions. Higher thresholds emphasize the
        strongest features of the map but may exclude flexible or poorly
        resolved components.

        In practice, users often evaluate several threshold values before
        selecting the one that best reflects the biological organization of
        the structure. The optimal threshold typically balances completeness
        and specificity.

        Segmentation Results

        The protocol identifies multiple regions within the density map and
        produces outputs representing these segmented components. Each region
        corresponds to a portion of the original density that can be inspected,
        visualized, or processed independently.

        Depending on the selected workflow, the segmented regions may remain as
        separate entities or be combined into a single identifier mask. The
        combined representation is particularly useful when visualizing the
        overall partitioning of the map while preserving the distinction
        between individual regions.

        Outputs and Their Interpretation

        Separate region outputs are useful when individual domains, subunits,
        or structural features need to be analyzed independently. Researchers
        can use these regions for focused refinement, targeted model building,
        structural comparison, or biological annotation.

        The identifier mask representation provides a compact overview of the
        segmentation result. Each segmented area is represented as a distinct
        labeled region within a single volume, making it easier to visualize
        the complete organization of the structure and assess relationships
        between neighboring components.

        Practical Recommendations

        For most biological applications, it is advisable to begin with a
        threshold close to the value used during map visualization and then
        adjust it according to the quality and continuity of the resulting
        regions. Visual inspection of the segmentation outcome remains an
        important part of validating biological relevance.

        Accurate symmetry assignment is equally important. When the biological
        symmetry of the assembly is known, providing the correct symmetry
        generally improves the consistency and interpretability of the
        segmented regions.

        Final Perspective

        Map segmentation is a powerful tool for transforming complex density
        maps into manageable structural components. By separating a map into
        biologically meaningful regions, researchers can better understand the
        organization of macromolecular assemblies, facilitate model building,
        and perform focused structural analyses that would be difficult using
        the complete density volume alone.
    """
    _label = 'segment map'

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection(label='Input data')
        form.addParam('inputVolume', params.PointerParam, pointerClass='Volume', label='Input volume', important=True,
                      help='Select a Volume to be segmented.')
        form.addParam('sym', params.StringParam, label='Map symmetry',
                      help='Point group symmetry of input volume (all point group symmetries are allowed '
                           'except C1).')
        form.addParam('threshold', params.FloatParam, default=0.0, label='Threshold',
                      help='Threshold of density map.')
        form.addParam('combine', params.BooleanParam, default=False, label='Combine masks?',
                      help='If yes, all the segmented regions detected will be combine into a '
                           'single identifier mask.')
        form.addParallelSection(threads=4, mpi=0)

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        self._insertFunctionStep('createSymmetryMatrixStep')
        self._insertFunctionStep('segmentStep')
        self._insertFunctionStep('createOutputStep')

    def createSymmetryMatrixStep(self):
        pathMap = os.path.abspath(self.inputVolume.get().getFileName())
        args = '%s symmetry=%s' % (pathMap, self.sym.get())
        Phenix.runPhenixProgram(Phenix.getProgram('map_symmetry.py'), args, cwd=self._getExtraPath())
        args = '%s > sym_mat.txt' % ('symmetry_from_map.ncs_spec')
        Mainmast.convertMatrix(self, args, cwd=self._getExtraPath())

    def segmentStep(self):
        pathMap = os.path.abspath(self.inputVolume.get().getFileName())
        pathMatrix = os.path.abspath(self._getExtraPath('sym_mat.txt'))
        args = '-i %s -Y %s -c %d -t %f -M -W > contour.cif' % (pathMap, pathMatrix, self.numberOfThreads.get(),
                                                                self.threshold.get())
        Mainmast.runSegmentation(self, args, cwd=self._getExtraPath())

    def createOutputStep(self):
        if self.combine.get():
            ih = ImageHandler()
            outMask = ih.createImage()
            for idx, image in enumerate(sorted(glob.glob(self._getExtraPath("region*.mrc")))):
                region = ih.read(image).getData()
                region[region != 0] = 1
                region *= (idx+1)
                if idx == 0:
                    outData = np.zeros(region.shape, float)
                outData += region
            outMask.setData(outData)
            ih.write(outMask, self._getExtraPath('outMask.mrc'))
            volume = Volume()
            volume.setSamplingRate(self.inputVolume.get().getSamplingRate())
            volume.setLocation(self._getExtraPath('outMask.mrc'))
            self._defineOutputs(outputMask=volume)
            self._defineSourceRelation(self.inputVolume, volume)
        else:
            outSet = self._createSetOfVolumes()
            samplingRate = self.inputVolume.get().getSamplingRate()
            outSet.setSamplingRate(samplingRate)
            for image in sorted(glob.glob(self._getExtraPath("region*.mrc"))):
                volume = Volume()
                volume.setSamplingRate(samplingRate)
                volume.setLocation(image)
                outSet.append(volume)
            self._defineOutputs(outputMasks=outSet)
            self._defineSourceRelation(self.inputVolume, outSet)

    # --------------------------- UTILS functions ------------------------------


    # --------------------------- INFO functions -----------------------------------
    def _summary(self):
        summary = []
        summary.append("Input Volume provided: %s\n"
                       % self.inputVolume.get().getFileName())
        if self.getOutputsSize() >= 1:
            regions = len(glob.glob(self._getExtraPath("region*.mrc")))
            if hasattr(self, 'outputMasks'):
                msg = ("A total of %d regions have been segmented" % regions)
                summary.append(msg)
            if hasattr(self, 'outputMask'):
                msg = ("Output regions combined to an indentifier mask with %d different "
                       "regions" % regions)
                summary.append(msg)
        else:
            summary.append("Segmentation not ready yet.")
        return summary

    def _methods(self):
        methodsMsgs = []
        methodsMsgs.append('*Input volume:* %s' % self.inputVolume.get().getFileName())
        methodsMsgs.append('*Map symmetry:* %s' % self.sym.get())
        methodsMsgs.append('*Map threshold:* %d' % self.threshold.get())
        methodsMsgs.append('*Regions combined:* %r' % self.combine.get())
        if self.getOutputsSize() >= 1:
            regions = len(glob.glob(self._getExtraPath("region*.mrc")))
            msg = ("*Regions segmented:* %d" % regions)
            methodsMsgs.append(msg)
        else:
            methodsMsgs.append("Segmentation not ready yet.")
        return methodsMsgs

