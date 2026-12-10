// site_film.swift - a film for the website's films page (site/films/), or a reel of several, as a small H.264 MP4 with
// its poster, made from the lab's own films: an animated GIF, WebP or PNG, an MP4 or MOV, or a folder of PNG or JPEG
// frames (the frames labfilm writes).
//
//   swiftc -O tools/site_film.swift -o /tmp/site_film
//   /tmp/site_film OUT.mp4 [--aspect 4:3 | --size 1280x720] [--max-width 960] [--kbps 600] [--fps 30] [--fade 0.4]
//                  [--poster OUT.jpg] [--poster-at 0.6] [--align-top] [--report OUT.json] INPUT[@FROM-TO] ...
//
// Every frame is placed whole on a canvas of one shape and never cropped. --aspect makes the smallest canvas of that
// shape that holds the first input at its own size, so nothing is resampled (unless --max-width makes it smaller);
// --size is a fixed canvas into which every input is scaled to fit, enlarged at most 2 times. The margins are filled by
// carrying each frame's own edge outward, averaged along the edge so a dithered background leaves no streaks, and eased
// into a much smoother copy of that edge, so the ground's gradient goes on but a body cut by the frame's edge does not
// run on to the border: a card shows one picture instead of a picture in a box. Nothing inside the frame is changed. A film whose top edge is a title
// bar keeps it at the top with --align-top, so the margin is made from the floor below instead of the bar.
//
// One input keeps the durations its frames have. Several make a reel at --fps frames per second, each cut to the next
// with a crossfade of --fade seconds. INPUT@FROM-TO keeps only that part of an input, as fractions of its length
// (film.gif@0.4-1 keeps the last 60 per cent). The poster is the output's frame at --poster-at of its length, on the
// same canvas, so the page shows no jump when the film starts. No audio; the index is at the front, so a browser starts
// playing before the whole file has arrived. --report writes what was made as JSON: the canvas, the length, the time of
// the poster's frame (a page starts the film there, so the poster never jumps) and where each clip of a reel starts.
// macOS only (AVFoundation, ImageIO, VideoToolbox); the films and posters
// are committed, so the site builds anywhere without it.
import AVFoundation
import CoreGraphics
import Foundation
import ImageIO
import UniformTypeIdentifiers
import VideoToolbox

func fail(_ message: String) -> Never {
    FileHandle.standardError.write((message + "\n").data(using: .utf8)!)
    exit(1)
}

// MARK: - arguments

struct Input { let path: String; let from: Double; let to: Double }
var outPath = "", posterPath: String? = nil
var aspect: (Double, Double)? = nil, fixedSize: (Int, Int)? = nil
var maxWidth = 1280, kbps = 600
var fps = 30.0, fade = 0.4, posterAt = 0.6
var alignTop = false
var reportPath: String? = nil
var inputs: [Input] = []

func pair(_ text: String, _ sep: Character) -> (Double, Double)? {
    let parts = text.split(separator: sep).map { Double($0) }
    guard parts.count == 2, let a = parts[0], let b = parts[1], a > 0, b > 0 else { return nil }
    return (a, b)
}

var argv = Array(CommandLine.arguments.dropFirst())
func value(_ flag: String) -> String {
    guard !argv.isEmpty else { fail("\(flag) needs a value") }
    return argv.removeFirst()
}
while !argv.isEmpty {
    let arg = argv.removeFirst()
    switch arg {
    case "--aspect": guard let a = pair(value(arg), ":") else { fail("--aspect W:H") }; aspect = a
    case "--size": guard let s = pair(value(arg), "x") else { fail("--size WxH") }; fixedSize = (Int(s.0), Int(s.1))
    case "--max-width": maxWidth = Int(value(arg)) ?? 1280
    case "--kbps": kbps = Int(value(arg)) ?? 600
    case "--fps": fps = Double(value(arg)) ?? 30
    case "--fade": fade = max(0, Double(value(arg)) ?? 0.4)
    case "--poster": posterPath = value(arg)
    case "--poster-at": posterAt = max(0, min(1, Double(value(arg)) ?? 0.6))
    case "--align-top": alignTop = true
    case "--report": reportPath = value(arg)
    default:
        if arg.hasPrefix("--") { fail("unknown option \(arg)") }
        if outPath.isEmpty { outPath = arg; continue }
        var path = arg, from = 0.0, to = 1.0
        if let at = arg.lastIndex(of: "@") {
            let window = arg[arg.index(after: at)...].split(separator: "-", omittingEmptySubsequences: false).map { Double($0) }
            guard window.count == 2, let a = window[0], let b = window[1] else { fail("bad window in \(arg): use @FROM-TO") }
            path = String(arg[..<at]); from = a; to = b
        }
        guard from >= 0, to <= 1, from < to else { fail("bad window in \(arg): FROM-TO are fractions, FROM < TO") }
        inputs.append(Input(path: path, from: from, to: to))
    }
}
guard !outPath.isEmpty, !inputs.isEmpty else {
    fail("usage: site_film OUT.mp4 [--aspect W:H | --size WxH] [--max-width N] [--kbps N] [--fps N] [--fade S] "
         + "[--poster OUT.jpg] [--poster-at F] [--align-top] [--report OUT.json] INPUT[@FROM-TO] ...")
}

// MARK: - sources: frames read in order, with their durations known before the first is decoded

class Source {
    var width = 0, height = 0
    var durations: [Double] = []
    let name: String
    init(name: String) { self.name = name }
    func image(_ i: Int) -> CGImage? { nil }  // called with i = 0, 1, 2, ... in order
}

/// An animated GIF, WebP or PNG (or one still), through ImageIO.
final class ImageFileSource: Source {
    let source: CGImageSource
    init(_ path: String) {
        guard let s = CGImageSourceCreateWithURL(URL(fileURLWithPath: path) as CFURL, nil) else { fail("cannot read \(path)") }
        source = s
        super.init(name: path)
        let count = CGImageSourceGetCount(s)
        guard count > 0, let first = CGImageSourceCreateImageAtIndex(s, 0, nil) else { fail("no frame in \(path)") }
        width = first.width; height = first.height
        durations = (0..<count).map { i in
            let props = CGImageSourceCopyPropertiesAtIndex(s, i, nil) as? [CFString: Any] ?? [:]
            let gif = props[kCGImagePropertyGIFDictionary] as? [CFString: Any]
            let webp = props[kCGImagePropertyWebPDictionary] as? [CFString: Any]
            let png = props[kCGImagePropertyPNGDictionary] as? [CFString: Any]
            let candidates: [Any?] = [gif?[kCGImagePropertyGIFUnclampedDelayTime], gif?[kCGImagePropertyGIFDelayTime],
                                      webp?[kCGImagePropertyWebPUnclampedDelayTime], webp?[kCGImagePropertyWebPDelayTime],
                                      png?[kCGImagePropertyAPNGUnclampedDelayTime], png?[kCGImagePropertyAPNGDelayTime]]
            for case let value as Double in candidates where value >= 0.02 { return value }
            return 0.1
        }
    }
    override func image(_ i: Int) -> CGImage? { CGImageSourceCreateImageAtIndex(source, i, nil) }
}

/// A folder of PNG or JPEG frames in name order, each lasting 1/fps.
final class FolderSource: Source {
    var files: [URL] = []
    init(_ path: String, fps: Double) {
        super.init(name: path)
        let folder = URL(fileURLWithPath: path)
        let names = ((try? FileManager.default.contentsOfDirectory(atPath: path)) ?? []).filter {
            let l = $0.lowercased(); return l.hasSuffix(".png") || l.hasSuffix(".jpg") || l.hasSuffix(".jpeg")
        }.sorted()
        guard !names.isEmpty else { fail("no PNG or JPEG frames in \(path)") }
        files = names.map { folder.appendingPathComponent($0) }
        guard let first = image(0) else { fail("cannot read \(files[0].path)") }
        width = first.width; height = first.height
        durations = Array(repeating: 1 / fps, count: files.count)
    }
    override func image(_ i: Int) -> CGImage? {
        guard i < files.count, let s = CGImageSourceCreateWithURL(files[i] as CFURL, nil) else { return nil }
        return CGImageSourceCreateImageAtIndex(s, 0, nil)
    }
}

/// An MP4 or MOV, decoded in order; durations from the presentation times, read first without decoding.
final class MovieSource: Source {
    let asset: AVURLAsset
    var reader: AVAssetReader?
    var output: AVAssetReaderTrackOutput?
    var next = 0
    init(_ path: String) {
        asset = AVURLAsset(url: URL(fileURLWithPath: path))
        super.init(name: path)
        guard let track = asset.tracks(withMediaType: .video).first else { fail("no video track in \(path)") }
        let size = track.naturalSize.applying(track.preferredTransform)
        width = Int(abs(size.width).rounded()); height = Int(abs(size.height).rounded())
        // presentation times of every sample, without decoding them
        guard let scan = try? AVAssetReader(asset: asset) else { fail("cannot read \(path)") }
        let raw = AVAssetReaderTrackOutput(track: track, outputSettings: nil)
        scan.add(raw)
        scan.startReading()
        var times: [Double] = []
        while let sample = raw.copyNextSampleBuffer() {
            if CMSampleBufferGetNumSamples(sample) > 0 { times.append(CMSampleBufferGetPresentationTimeStamp(sample).seconds) }
        }
        times.sort()
        guard !times.isEmpty else { fail("no frames in \(path)") }
        let end = asset.duration.seconds
        durations = times.indices.map { i in
            let d = (i + 1 < times.count ? times[i + 1] : max(end, times[i] + 1 / 30)) - times[i]
            return d > 0.001 ? d : 1 / 30
        }
        guard let r = try? AVAssetReader(asset: asset) else { fail("cannot read \(path)") }
        let o = AVAssetReaderTrackOutput(track: track, outputSettings: [kCVPixelBufferPixelFormatTypeKey as String: kCVPixelFormatType_32BGRA])
        r.add(o)
        r.startReading()
        reader = r; output = o
    }
    override func image(_ i: Int) -> CGImage? {
        guard i == next, let output = output else { fail("\(name): frames must be read in order") }
        next += 1
        while let sample = output.copyNextSampleBuffer() {
            guard let pixels = CMSampleBufferGetImageBuffer(sample) else { continue }
            var image: CGImage?
            VTCreateCGImageFromCVPixelBuffer(pixels, options: nil, imageOut: &image)
            return image
        }
        return nil
    }
}

func open(_ input: Input) -> Source {
    var isDir: ObjCBool = false
    guard FileManager.default.fileExists(atPath: input.path, isDirectory: &isDir) else { fail("no such input: \(input.path)") }
    if isDir.boolValue { return FolderSource(input.path, fps: fps) }
    let ext = (input.path as NSString).pathExtension.lowercased()
    if ["mp4", "mov", "m4v"].contains(ext) { return MovieSource(input.path) }
    return ImageFileSource(input.path)
}

let sources = inputs.map(open)

// MARK: - the canvas

var W: Int, H: Int
if let s = fixedSize {
    (W, H) = s
} else if let a = aspect {
    let w0 = Double(sources[0].width), h0 = Double(sources[0].height)
    if w0 / h0 < a.0 / a.1 { H = Int(h0); W = Int((h0 * a.0 / a.1).rounded(.up)) } else { W = Int(w0); H = Int((w0 * a.1 / a.0).rounded(.up)) }
} else {
    (W, H) = (sources[0].width, sources[0].height)
}
if W > maxWidth { H = Int((Double(H) * Double(maxWidth) / Double(W)).rounded()); W = maxWidth }
W -= W % 2; H -= H % 2  // H.264 wants even sizes
guard W >= 16, H >= 16 else { fail("canvas \(W)x\(H) is too small") }

/// Where a source sits on the canvas: centred, whole, at scale 1 or below (or up to 2 on a fixed canvas).
func placement(_ s: Source) -> (left: Int, top: Int, w: Int, h: Int) {
    var scale = min(Double(W) / Double(s.width), Double(H) / Double(s.height))
    scale = fixedSize == nil ? min(scale, 1) : min(scale, 2)
    let w = min(W, Int((Double(s.width) * scale).rounded())), h = min(H, Int((Double(s.height) * scale).rounded()))
    return ((W - w) / 2, alignTop ? 0 : (H - h) / 2, w, h)
}

let rgb = CGColorSpaceCreateDeviceRGB()
let bitmapInfo = CGImageAlphaInfo.premultipliedFirst.rawValue | CGBitmapInfo.byteOrder32Little.rawValue

/// Draws one frame on a BGRA canvas at its placement and fills the margins from its own edges.
func compose(_ image: CGImage, _ s: Source, into data: UnsafeMutableRawPointer, bytesPerRow bpr: Int) {
    let ctx = CGContext(data: data, width: W, height: H, bitsPerComponent: 8, bytesPerRow: bpr, space: rgb, bitmapInfo: bitmapInfo)!
    ctx.interpolationQuality = .high
    ctx.setFillColor(red: 13 / 255, green: 16 / 255, blue: 22 / 255, alpha: 1)  // the films' dark ground, under any transparency
    ctx.fill(CGRect(x: 0, y: 0, width: W, height: H))
    let p = placement(s)
    ctx.draw(image, in: CGRect(x: p.left, y: H - p.top - p.h, width: p.w, height: p.h))
    fillMargins(data.assumingMemoryBound(to: UInt8.self), bpr: bpr, p)
}

/// The edge of the picture, averaged over a thin band and smoothed along the edge, carried outward and eased within
/// `fadeLen` pixels into a calmer colour: beside the picture the same edge smoothed far more, so the ground's vertical
/// gradient continues; above and below it the edge's median colour, so a body that touches the frame's edge leaves no
/// streak or glow on the way to the border.
func fillMargins(_ px: UnsafeMutablePointer<UInt8>, bpr: Int, _ p: (left: Int, top: Int, w: Int, h: Int)) {
    let band = max(1, min(6, min(p.w, p.h) / 8)), fadeLen = 40.0
    func smooth(_ v: [Double], _ n: Int, _ radius: Int = 8) -> [Double] {  // a box filter along the edge, 3 channels interleaved
        var out = v
        for i in 0..<n {
            let a = max(0, i - radius), b = min(n - 1, i + radius)
            for c in 0..<3 {
                var sum = 0.0
                for j in a...b { sum += v[j * 3 + c] }
                out[i * 3 + c] = sum / Double(b - a + 1)
            }
        }
        return out
    }
    func coarse(_ v: [Double], _ n: Int) -> [Double] { smooth(smooth(v, n, 48), n, 48) }  // a wide, soft kernel
    func flat(_ v: [Double], _ n: Int) -> [Double] {  // the edge's median colour, everywhere along it
        let m = (0..<3).map { c in (0..<n).map { v[$0 * 3 + c] }.sorted()[n / 2] }
        return (0..<n * 3).map { m[$0 % 3] }
    }
    /// writes the colour at distance d (pixels) from the picture's edge, from the edge colour e towards its coarse form m
    func put(_ q: UnsafeMutablePointer<UInt8>, _ e: [Double], _ i: Int, _ m: [Double], _ d: Int) {
        let s = min(1, Double(d) / fadeLen), k = s * s * (3 - 2 * s)
        for c in 0..<3 { q[c] = UInt8((e[i * 3 + c] * (1 - k) + m[i * 3 + c] * k).rounded()) }
        q[3] = 255
    }
    if p.left > 0 || p.left + p.w < W {  // pillarbox: per row
        var l = [Double](repeating: 0, count: p.h * 3), r = l
        for y in 0..<p.h {
            let row = px + (p.top + y) * bpr
            for k in 0..<band {
                let a = row + (p.left + k) * 4, b = row + (p.left + p.w - 1 - k) * 4
                for c in 0..<3 { l[y * 3 + c] += Double(a[c]); r[y * 3 + c] += Double(b[c]) }
            }
        }
        for i in l.indices { l[i] /= Double(band); r[i] /= Double(band) }
        l = smooth(l, p.h); r = smooth(r, p.h)
        let ml = coarse(l, p.h), mr = coarse(r, p.h)
        for y in 0..<p.h {
            let row = px + (p.top + y) * bpr
            for x in 0..<p.left { put(row + x * 4, l, y, ml, p.left - x) }
            for x in (p.left + p.w)..<W { put(row + x * 4, r, y, mr, x - (p.left + p.w) + 1) }
        }
    }
    if p.top > 0 || p.top + p.h < H {  // letterbox: per column, across the whole width (the side margins included)
        var t = [Double](repeating: 0, count: W * 3), b = t
        for k in 0..<band {
            let rt = px + (p.top + k) * bpr, rb = px + (p.top + p.h - 1 - k) * bpr
            for x in 0..<W { for c in 0..<3 { t[x * 3 + c] += Double(rt[x * 4 + c]); b[x * 3 + c] += Double(rb[x * 4 + c]) } }
        }
        for i in t.indices { t[i] /= Double(band); b[i] /= Double(band) }
        t = smooth(t, W); b = smooth(b, W)
        let mt = flat(t, W), mb = flat(b, W)  // above and below, a floor or a sky: flat, so a cut body leaves no glow
        for y in 0..<p.top {
            let row = px + y * bpr
            for x in 0..<W { put(row + x * 4, t, x, mt, p.top - y) }
        }
        for y in (p.top + p.h)..<H {
            let row = px + y * bpr
            for x in 0..<W { put(row + x * 4, b, x, mb, y - (p.top + p.h) + 1) }
        }
    }
}

// MARK: - the writer

let output = URL(fileURLWithPath: outPath)
try? FileManager.default.removeItem(at: output)
let writer: AVAssetWriter
do { writer = try AVAssetWriter(outputURL: output, fileType: .mp4) } catch { fail("cannot write \(outPath): \(error)") }
writer.shouldOptimizeForNetworkUse = true
let input = AVAssetWriterInput(mediaType: .video, outputSettings: [
    AVVideoCodecKey: AVVideoCodecType.h264,
    AVVideoWidthKey: W,
    AVVideoHeightKey: H,
    AVVideoCompressionPropertiesKey: [
        AVVideoAverageBitRateKey: kbps * 1000,
        AVVideoProfileLevelKey: AVVideoProfileLevelH264HighAutoLevel,
        AVVideoMaxKeyFrameIntervalKey: sources.count > 1 ? Int(fps * 2) : 48,
    ],
])
input.expectsMediaDataInRealTime = false
let adaptor = AVAssetWriterInputPixelBufferAdaptor(assetWriterInput: input, sourcePixelBufferAttributes: [
    kCVPixelBufferPixelFormatTypeKey as String: kCVPixelFormatType_32BGRA,
    kCVPixelBufferWidthKey as String: W,
    kCVPixelBufferHeightKey as String: H,
])
writer.add(input)
guard writer.startWriting() else { fail("cannot start writing: \(String(describing: writer.error))") }
writer.startSession(atSourceTime: .zero)
let timescale: CMTimeScale = 600
var frames = 0, posterDone = posterPath == nil, posterShownAt = 0.0

func writePoster(_ pixels: CVPixelBuffer) {
    guard let path = posterPath else { return }
    let ctx = CGContext(data: CVPixelBufferGetBaseAddress(pixels), width: W, height: H, bitsPerComponent: 8,
                        bytesPerRow: CVPixelBufferGetBytesPerRow(pixels), space: rgb, bitmapInfo: bitmapInfo)!
    guard let image = ctx.makeImage(),
          let dst = CGImageDestinationCreateWithURL(URL(fileURLWithPath: path) as CFURL, UTType.jpeg.identifier as CFString, 1, nil)
    else { fail("cannot write \(path)") }
    CGImageDestinationAddImage(dst, image, [kCGImageDestinationLossyCompressionQuality: 0.78] as CFDictionary)
    guard CGImageDestinationFinalize(dst) else { fail("cannot finish \(path)") }
    posterDone = true
}

/// Appends one canvas, made by draw, shown from time t.
func emit(at t: Double, poster: Bool, _ draw: (UnsafeMutableRawPointer, Int) -> Void) {
    guard let pool = adaptor.pixelBufferPool else { fail("no pixel buffer pool: \(String(describing: writer.error))") }
    var buffer: CVPixelBuffer?
    CVPixelBufferPoolCreatePixelBuffer(nil, pool, &buffer)
    guard let pixels = buffer else { fail("no pixel buffer") }
    CVPixelBufferLockBaseAddress(pixels, [])
    draw(CVPixelBufferGetBaseAddress(pixels)!, CVPixelBufferGetBytesPerRow(pixels))
    if poster && !posterDone { writePoster(pixels); posterShownAt = t }
    CVPixelBufferUnlockBaseAddress(pixels, [])
    while !input.isReadyForMoreMediaData { usleep(2000) }
    adaptor.append(pixels, withPresentationTime: CMTime(seconds: t, preferredTimescale: timescale))
    frames += 1
}

/// A source's frames inside its window, in order: (image, start, end) in the source's own seconds from the window start.
final class Cursor {
    let s: Source
    let starts: [Double]
    let a: Double, b: Double  // the window, in seconds of the source
    var i = -1
    var current: CGImage?
    init(_ s: Source, _ input: Input) {
        self.s = s
        var t = 0.0, st: [Double] = []
        for d in s.durations { st.append(t); t += d }
        starts = st
        a = input.from * t; b = input.to * t
    }
    var length: Double { b - a }
    /// The frame shown at u seconds into the window (frames are decoded in order, never twice).
    func frame(at u: Double) -> CGImage? {
        let target = a + max(0, u)
        var k = max(i, 0)
        while k + 1 < starts.count && starts[k + 1] <= target { k += 1 }
        while i < k { i += 1; let img = s.image(i); if img != nil || current == nil { current = img } }
        return current
    }
}

var total = 0.0
var clipStarts: [Double] = [0], clipLengths: [Double] = []
if sources.count == 1 {
    // one film: every frame of the window, for as long as the source shows it
    let c = Cursor(sources[0], inputs[0])
    let posterTime = c.length * posterAt
    var k = 0
    while k < c.starts.count && c.starts[k] + c.s.durations[k] <= c.a + 1e-9 { k += 1 }
    var t = 0.0
    while k < c.starts.count && c.starts[k] < c.b - 1e-9 {
        let end = min(c.starts[k] + c.s.durations[k], c.b) - c.a
        let begin = max(c.starts[k] - c.a, 0)
        guard let image = c.frame(at: begin) else { break }
        emit(at: t, poster: posterTime < end) { data, bpr in compose(image, c.s, into: data, bytesPerRow: bpr) }
        t = end
        k += 1
    }
    total = t
    clipLengths = [t]
} else {
    // a reel: clip k starts where clip k-1 ends minus the crossfade; frames at a fixed rate
    let cursors = zip(sources, inputs).map { Cursor($0.0, $0.1) }
    var starts: [Double] = []
    var t0 = 0.0
    for c in cursors { starts.append(t0); t0 += c.length - fade }
    total = t0 + fade
    clipStarts = starts; clipLengths = cursors.map { $0.length }
    let n = Int((total * fps).rounded(.down))
    let bytes = H * W * 4
    let scratch = UnsafeMutableRawPointer.allocate(byteCount: bytes, alignment: 64)
    defer { scratch.deallocate() }
    for f in 0..<n {
        let t = Double(f) / fps
        let active = cursors.indices.filter { t >= starts[$0] && t < starts[$0] + cursors[$0].length }
        guard let first = active.first, let a = cursors[first].frame(at: t - starts[first]) else { continue }
        emit(at: t, poster: t >= total * posterAt) { data, bpr in
            compose(a, cursors[first].s, into: data, bytesPerRow: bpr)
            if active.count > 1, let second = active.last, let b = cursors[second].frame(at: t - starts[second]) {
                let mix = min(1, max(0, (t - starts[second]) / max(fade, 1e-6)))
                compose(b, cursors[second].s, into: scratch, bytesPerRow: W * 4)
                let top = CGContext(data: scratch, width: W, height: H, bitsPerComponent: 8, bytesPerRow: W * 4, space: rgb,
                                    bitmapInfo: bitmapInfo)!.makeImage()!
                let ctx = CGContext(data: data, width: W, height: H, bitsPerComponent: 8, bytesPerRow: bpr, space: rgb,
                                    bitmapInfo: bitmapInfo)!
                ctx.setAlpha(CGFloat(mix * mix * (3 - 2 * mix)))  // smoothstep, so the cut has no visible start or end
                ctx.draw(top, in: CGRect(x: 0, y: 0, width: W, height: H))
            }
        }
    }
}

input.markAsFinished()
writer.endSession(atSourceTime: CMTime(seconds: total, preferredTimescale: timescale))
let done = DispatchSemaphore(value: 0)
writer.finishWriting { done.signal() }
done.wait()
guard writer.status == .completed else { fail("writing failed: \(String(describing: writer.error))") }
// AVAssetWriter can leave its first-pass file (OUT.mp4.sb-...) beside the network-optimised one; it is a duplicate
let folder = output.deletingLastPathComponent(), leftover = output.lastPathComponent + ".sb-"
for name in (try? FileManager.default.contentsOfDirectory(atPath: folder.path)) ?? [] where name.hasPrefix(leftover) {
    try? FileManager.default.removeItem(at: folder.appendingPathComponent(name))
}
let size = (try? FileManager.default.attributesOfItem(atPath: outPath)[.size] as? Int) ?? 0
if let path = reportPath {
    let report: [String: Any] = [
        "film": outPath, "bytes": size, "width": W, "height": H, "frames": frames,
        "seconds": (total * 1000).rounded() / 1000, "poster": posterPath ?? NSNull(),
        "poster_s": (posterShownAt * 1000).rounded() / 1000, "kbps": kbps,
        "clips": zip(clipStarts, clipLengths).map { ["start_s": ($0.0 * 1000).rounded() / 1000, "length_s": ($0.1 * 1000).rounded() / 1000] },
    ]
    let data = try! JSONSerialization.data(withJSONObject: report, options: [.prettyPrinted, .sortedKeys])
    FileManager.default.createFile(atPath: path, contents: data)
}
print(String(format: "%@: %d frames, %.1f s, %dx%d, %.0f kB%@", outPath, frames, total, W, H, Double(size) / 1000,
             posterPath.map { ", poster \($0)" } ?? ""))
