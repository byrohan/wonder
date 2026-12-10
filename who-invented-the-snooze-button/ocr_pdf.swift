// Transcribe selected pages of a scanned patent or periodical on macOS.
import AppKit
import Foundation
import PDFKit
import Vision

func fail(_ message: String) -> Never {
    FileHandle.standardError.write(Data((message + "\n").utf8))
    exit(1)
}

let args = CommandLine.arguments
guard (args.count == 4 || (args.count == 5 && args[4] == "two")), let first = Int(args[2]), let last = Int(args[3]),
      let document = PDFDocument(url: URL(fileURLWithPath: args[1])),
      first >= 1, last >= first, last <= document.pageCount else {
    fail("Usage: swift ocr_pdf.swift FILE FIRST_PAGE LAST_PAGE [two] (one-based pages, optional two columns)")
}

for number in first...last {
    try autoreleasepool {
        guard let page = document.page(at: number - 1) else {
            fail("Could not open page \(number)")
        }
        let bounds = page.bounds(for: .mediaBox)
        let scale = 3200 / max(bounds.width, bounds.height)
        let size = NSSize(width: bounds.width * scale, height: bounds.height * scale)
        let rendered = page.thumbnail(of: size, for: .mediaBox)
        guard let image = rendered.cgImage(forProposedRect: nil, context: nil, hints: nil) else {
            fail("Could not render page \(number)")
        }
        let regions = args.count == 5
            ? [CGRect(x: 0, y: 0, width: 0.50, height: 1),
               CGRect(x: 0.50, y: 0, width: 0.50, height: 1)]
            : [CGRect(x: 0, y: 0, width: 1, height: 1)]
        print("PDF page \(number)")
        for region in regions {
            let request = VNRecognizeTextRequest()
            request.recognitionLevel = .accurate
            request.recognitionLanguages = ["en-US"]
            request.regionOfInterest = region
            try VNImageRequestHandler(cgImage: image).perform([request])
            for observation in request.results ?? [] {
                if let text = observation.topCandidates(1).first?.string {
                    print(text)
                }
            }
        }
    }
}
