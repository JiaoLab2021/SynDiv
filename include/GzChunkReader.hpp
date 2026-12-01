#pragma once
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <zlib.h>

// Read lines from a plain or gzip text file through a chunk buffer; the last line may lack a newline.
class GzChunkReader {
public:
    explicit GzChunkReader(const std::string& file_path, const size_t chunk_size = 1024 * 1024)
        : file_path_(file_path), chunk_size_(chunk_size), chunk_buffer_(new char[chunk_size_])
    {
        file_ = gzopen(file_path_.c_str(), "rb");
        if (!file_) {
            throw std::runtime_error("'" + file_path_ + "': cannot open (if the file exists, raise 'ulimit -n').");
        }
    }

    ~GzChunkReader() {
        if (file_) {
            gzclose(file_);
        }
    }

    GzChunkReader(const GzChunkReader&) = delete;
    GzChunkReader& operator=(const GzChunkReader&) = delete;

    // Read the next line without its newline; false at the end of the file.
    bool read_line(std::string& line) {
        line.clear();

        while (true) {
            if (buffer_pos_ == buffer_end_ && !read_chunk()) {
                return !line.empty();
            }

            const char* line_begin = chunk_buffer_.get() + buffer_pos_;
            const char* line_end = static_cast<const char*>(memchr(line_begin, '\n', buffer_end_ - buffer_pos_));
            if (line_end) {
                line.append(line_begin, line_end - line_begin);
                buffer_pos_ += static_cast<size_t>(line_end - line_begin) + 1;
                return true;
            }
            line.append(line_begin, buffer_end_ - buffer_pos_);
            buffer_pos_ = buffer_end_;
        }
    }

private:
    // Fill the buffer; false at the end of the file, throws on a damaged or truncated file.
    bool read_chunk() {
        const int bytes = gzread(file_, chunk_buffer_.get(), static_cast<unsigned>(chunk_size_));
        int status = Z_OK;
        const char* message = gzerror(file_, &status);
        if (bytes < 0 || (status != Z_OK && status != Z_STREAM_END)) {
            throw std::runtime_error("'" + file_path_ + "': read error (" + message + ").");
        }
        buffer_pos_ = 0;
        buffer_end_ = static_cast<size_t>(bytes);
        return bytes > 0;
    }

    std::string file_path_;
    size_t chunk_size_;
    std::unique_ptr<char[]> chunk_buffer_;
    size_t buffer_pos_ = 0;
    size_t buffer_end_ = 0;
    gzFile file_ = nullptr;
};
