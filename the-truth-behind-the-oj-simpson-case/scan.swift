// Optional local OCR of the public scans. macOS with Command Line Tools.
// Usage: swiftc scan.swift -o scan && ./scan input.pdf output-directory [start] [end]
// Never use OCR as a substitute for reading the page image.
import Foundation
import CoreGraphics
import Vision

let args = CommandLine.arguments
guard args.count >= 3, let pdf = CGPDFDocument(URL(fileURLWithPath: args[1]) as CFURL) else {
    fatalError("Supply an input PDF and a private output directory")
}
let out = URL(fileURLWithPath: args[2], isDirectory: true)
try FileManager.default.createDirectory(at: out, withIntermediateDirectories: true)
let start = args.count >= 4 ? Int(args[3])! : 1
let stop = args.count >= 5 ? Int(args[4])! : pdf.numberOfPages
precondition(start >= 1 && start <= stop && stop <= pdf.numberOfPages)
for i in start...stop {
    try autoreleasepool {
        let target = out.appendingPathComponent(String(format: "%04d.txt", i))
        if FileManager.default.fileExists(atPath: target.path) { return }
        guard let page = pdf.page(at: i) else { fatalError("Missing page") }
        let media = page.getBoxRect(.mediaBox)
        let scale = 2100.0 / max(media.width, media.height)
        let width = Int((media.width*scale).rounded()), height = Int((media.height*scale).rounded())
        let rect = CGRect(x: 0, y: 0, width: width, height: height)
        guard let context = CGContext(data: nil, width: width, height: height, bitsPerComponent: 8,
                                      bytesPerRow: 0, space: CGColorSpaceCreateDeviceRGB(),
                                      bitmapInfo: CGImageAlphaInfo.noneSkipLast.rawValue) else {
            fatalError("Cannot rasterize")
        }
        context.setFillColor(gray: 1.0, alpha: 1.0)
        context.fill(rect)
        context.concatenate(page.getDrawingTransform(.mediaBox, rect: rect, rotate: 0, preserveAspectRatio: true))
        context.drawPDFPage(page)
        let request = VNRecognizeTextRequest()
        request.recognitionLevel = .accurate
        request.recognitionLanguages = ["en-US"]
        request.usesLanguageCorrection = false
        request.preferBackgroundProcessing = true
        try VNImageRequestHandler(cgImage: context.makeImage()!,options: [:]).perform([request])
        let lines = (request.results ?? []).compactMap { $0.topCandidates(1).first?.string }
        try lines.joined(separator: "\n").write(to: target, atomically: true, encoding: .utf8)
        if i == start || i % 25 == 0 || i == stop {
            FileHandle.standardError.write(Data("\(Date()) \(args[1]) \(i) of \(stop)\n".utf8))
        }
    }
}
