// Read local report crops with built-in Vision. No network service.
import Foundation
import Vision
import ImageIO

for path in CommandLine.arguments.dropFirst() {
    try autoreleasepool {
        let url = URL(fileURLWithPath:path)
        let handler = VNImageRequestHandler(url:url,options:[:])
        let task = VNRecognizeTextRequest()
        task.recognitionLevel = .accurate
        task.usesLanguageCorrection = false
        task.recognitionLanguages = ["en-US"]
        try handler.perform([task])
        var lines = [String]()
        for result in task.results ?? [] {
            if let line = result.topCandidates(1).first {
                let b = result.boundingBox
                lines.append(String(format:"%.5f\t%.5f\t",b.minX,1-b.maxY)+line.string)
            }
        }
        let destination = url.deletingPathExtension().appendingPathExtension("txt")
        try lines.joined(separator:"\n").write(to:destination,atomically:true,encoding:.utf8)
        print(url.lastPathComponent,lines.count)
    }
}
