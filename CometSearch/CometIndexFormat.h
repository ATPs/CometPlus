// Shared on-disk index format identification for readers, probes, and writers.
// Release versions are provenance only; change this format version only when
// the stored layout or required interpretation changes incompatibly.
#ifndef COMET_INDEX_FORMAT_H
#define COMET_INDEX_FORMAT_H

#include <string>

namespace CometIndexFormat
{
   constexpr int iCurrentVersion = 5;

   inline bool ValidateHeader(const std::string& sLine,
                             const std::string& sPath,
                             std::string& sError)
   {
      sError.clear();
      const std::string sPrefix = "Comet index database v";
      const std::string sLegacyPeptide = "Comet peptide index database.";
      const std::string sLegacyFragment = "Comet fragment ion index plain peptides.";
      std::string sFormat;
      std::string sReason;
      std::string sRebuild = "-i (fragment ion index) or -j (peptide index)";
      bool bRecognized = false;

      if (sLine.compare(0, sPrefix.size(), sPrefix) == 0)
      {
         const size_t tStart = sPrefix.size();
         size_t tEnd = tStart;
         while (tEnd < sLine.size() && sLine[tEnd] >= '0' && sLine[tEnd] <= '9')
            ++tEnd;

         // Require the complete version token, including its terminating period.
         // In particular, v50 and v5x must never pass as v5.
         if (tEnd > tStart && tEnd < sLine.size() && sLine[tEnd] == '.'
            && (tEnd + 1 == sLine.size() || sLine[tEnd + 1] == ' '
               || sLine[tEnd + 1] == '\t' || sLine[tEnd + 1] == '\r'
               || sLine[tEnd + 1] == '\n'))
         {
            const std::string sVersion = sLine.substr(tStart, tEnd - tStart);
            if (sVersion == std::to_string(iCurrentVersion))
               return true;
            sFormat = "unified v" + sVersion;
            sReason = "No reader is available for this on-disk format.";
            bRecognized = true;
         }
      }
      else if (sLine.compare(0, sLegacyPeptide.size(), sLegacyPeptide) == 0)
      {
         sFormat = "legacy peptide index";
         sReason = "Its expanded peptide records and mass-bin footer differ from the supported layout.";
         sRebuild = "-j (peptide index)";
         bRecognized = true;
      }
      else if (sLine.compare(0, sLegacyFragment.size(), sLegacyFragment) == 0)
      {
         sFormat = "legacy fragment ion index";
         sReason = "Its stored modification permutations and three-offset footer differ from the supported layout.";
         sRebuild = "-i (fragment ion index)";
         bRecognized = true;
      }

      if (!bRecognized)
      {
         sFormat = sLine.empty() ? "empty file" : "unrecognized or malformed format";
         sReason = "The file may be truncated, corrupt, or not a Comet index.";
      }

      sError = " Error - \"" + sPath + "\": "
         + (bRecognized ? "unsupported index format " : "invalid index header (")
         + sFormat + (bRecognized ? ". " : "). ")
         + "Supported format: unified v" + std::to_string(iCurrentVersion) + ". "
         + sReason + " Compatibility depends on the index format, not the Comet release version. "
         + "Rebuild from the FASTA with " + sRebuild + ".\n";
      return false;
   }
}

#endif
