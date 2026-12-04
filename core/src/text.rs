//! The text of a file that does not say what encoding it is in: GenBank, EMBL, FASTA, BED, a CSV of primers.
//!
//! Everything this program writes is UTF-8, and so is almost everything it reads, but a file that has been through a
//! Windows program holds single bytes for the characters outside ASCII (`’` is 0x92). Such a file is not valid UTF-8,
//! and refusing it, or replacing the byte with `U+FFFD`, costs the user real text. So: UTF-8, then Windows-1252, then
//! Latin-1, the first that decodes wins.
//!
//! UTF-8 is tried first because it can say no: it is multi-byte and self-checking, so a file that decodes is almost
//! certainly UTF-8 and nothing else is guessed. Windows-1252 comes next because it is what a Windows program writes,
//! and it leaves 5 of the 256 bytes undefined. Latin-1 defines all 256, so the chain can never fail.

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// 0x80..=0x9F in Windows-1252; `\0` for the 5 bytes it does not define. The other 224 bytes are Latin-1, which is the
/// identity: byte 0xE9 is `U+00E9`.
const HIGH: [char; 32] = [
    '\u{20AC}', '\0', '\u{201A}', '\u{0192}', '\u{201E}', '\u{2026}', '\u{2020}', '\u{2021}',
    '\u{02C6}', '\u{2030}', '\u{0160}', '\u{2039}', '\u{0152}', '\0', '\u{017D}', '\0',
    '\0', '\u{2018}', '\u{2019}', '\u{201C}', '\u{201D}', '\u{2022}', '\u{2013}', '\u{2014}',
    '\u{02DC}', '\u{2122}', '\u{0161}', '\u{203A}', '\u{0153}', '\0', '\u{017E}', '\u{0178}',
];

/// The byte order mark some Windows programs put at the start of a UTF-8 file. It is not part of the text.
pub const UTF8_BOM: &[u8] = &[0xEF, 0xBB, 0xBF];

/// The lines of a text file read line by line (a track, a signal), whatever was done to the file on the way: a file that
/// starts with the gzip mark is decompressed, whatever its name (bgzip or plain gzip: a bgzip file is a gzip file of several
/// members), a byte order mark is dropped, a line ends at LF or CRLF, and each line is decoded on its own (`decode`), so one
/// byte that is not UTF-8 costs neither the file nor the character.
pub fn lines(path: &Path) -> io::Result<impl Iterator<Item = io::Result<String>>> {
    let mut file = BufReader::new(File::open(path)?);
    let reader: Box<dyn BufRead> = if file.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    Ok(reader.split(b'\n').enumerate().map(|(n, line)| line.map(|mut bytes| {
        if n == 0 && bytes.starts_with(UTF8_BOM) {
            bytes.drain(..UTF8_BOM.len());
        }
        if bytes.last() == Some(&b'\r') {
            bytes.pop();
        }
        decode(bytes).0
    })))
}

/// The text of `bytes`, and the encoding it had to be read as (`None` when it was already UTF-8, the usual case).
/// Never fails: the last encoding of the chain defines every byte.
pub fn decode(bytes: Vec<u8>) -> (String, Option<&'static str>) {
    let bytes = match String::from_utf8(bytes) {
        Ok(text) => return (text, None),
        Err(e) => e.into_bytes(),
    };
    match bytes.iter().map(|&b| table(b)).collect::<Option<String>>() {
        Some(text) => (text, Some("Windows-1252")),
        None => (bytes.iter().map(|&b| b as char).collect(), Some("Latin-1")),
    }
}

/// The character of byte `b` in Windows-1252, or `None` for one of the 5 bytes it does not define.
fn table(b: u8) -> Option<char> {
    match b {
        0x80..=0x9F => Some(HIGH[b as usize - 0x80]).filter(|&c| c != '\0'),
        _ => Some(b as char),
    }
}

/// What to tell the user about a file read as `charset`: the next save writes it as UTF-8, so its bytes will change.
pub fn note(charset: &str) -> String {
    format!("The file is not UTF-8: it was read as {charset}. Saving it writes it as UTF-8, so a program that expects the old encoding may read it differently.")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn t01_50_text_is_decoded_as_utf_8_then_windows_1252_then_latin_1() {
        // UTF-8 wins when it decodes, and says nothing: "é" is two bytes there, one byte in the other two.
        assert_eq!(decode("héllo ✓".as_bytes().to_vec()), ("héllo ✓".to_string(), None));
        assert_eq!(decode(Vec::new()), (String::new(), None));

        // 0x92: not UTF-8. Windows-1252 has the character that was meant (’); Latin-1 would give a C1 control.
        assert_eq!(decode(vec![b'i', b't', 0x92, b's']), ("it’s".to_string(), Some("Windows-1252")));
        // 0xE9: the two agree, so the chain stopping at the first is not a choice between them.
        assert_eq!(decode(vec![0xE9]), ("é".to_string(), Some("Windows-1252")));
        // 0x81: Windows-1252 does not define it, so Latin-1 reads the whole run -- including the 0x92, which is why
        // the chain tries each encoding on the whole text and never mixes two.
        assert_eq!(decode(vec![0x81, 0x92]), ("\u{81}\u{92}".to_string(), Some("Latin-1")));

        // Never fails, whatever the file holds: every single byte, and all 256 at once.
        for b in 0..=255u8 {
            let (text, charset) = decode(vec![b]);
            assert_eq!(text.chars().count(), 1, "{b:#04x}");
            assert_eq!(charset.is_none(), b < 0x80, "{b:#04x}");
        }
        assert_eq!(decode((0..=255u8).collect()).1, Some("Latin-1"));
    }
}
