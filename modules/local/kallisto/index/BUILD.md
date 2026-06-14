# Building Multi-Architecture Docker Container

This Dockerfile can be built for multiple architectures (Linux x86_64 and ARM64/Apple Silicon).

## Understanding the "Illegal Instruction" Error

The "Illegal instruction" error occurs when binaries inside the container are compiled with CPU instructions not supported by the host. This Dockerfile solves this by:

1. **Using conda/mamba packages**: Conda automatically installs architecture-specific pre-compiled binaries
2. **Multi-stage build**: Ensures binaries are correctly installed for each target architecture
3. **Proper platform handling**: Docker buildx handles architecture selection automatically

## Prerequisites

1. Enable Docker buildx (usually enabled by default in Docker Desktop):
   ```bash
   docker buildx version
   ```

2. **Use the default builder** (RECOMMENDED - works on all platforms):
   ```bash
   # The default builder supports multi-arch builds and works on ARM Macs
   docker buildx use default
   docker buildx inspect default
   ```
   
   **Important**: On ARM Macs (Apple Silicon), the `docker-container` driver often causes "exec format error". 
   Always use the default builder for multi-arch builds on ARM Macs.
   
   **If you have a corrupted custom builder, remove it**:
   ```bash
   docker buildx rm multiarch  # Remove if exists
   docker buildx use default    # Switch to default
   ```

3. Verify QEMU is available (for cross-platform builds):
   ```bash
   docker run --rm --privileged multiarch/qemu-user-static --reset -p yes
   ```

## Building for Multiple Architectures

### Build and push to registry (RECOMMENDED):
This ensures each architecture gets the correct binaries:
```bash
# Make sure you're using the default builder
docker buildx use default

# Build and push for multiple architectures
docker buildx build \
  --platform linux/amd64,linux/arm64 \
  --tag docker.io/nemat1976/kallistobustools:v0.0.1 \
  --push \
  -f Dockerfile .
```

### Build for specific architecture (for testing):
```bash
# For AMD64 (x86_64)
docker buildx build \
  --platform linux/amd64 \
  --tag kallistobustools:v0.0.1-amd64 \
  --load \
  -f Dockerfile .

# For ARM64 (Apple Silicon)
docker buildx build \
  --platform linux/arm64 \
  --tag kallistobustools:v0.0.1-arm64 \
  --load \
  -f Dockerfile .
```

### Verify the built image supports multiple architectures:
```bash
docker buildx imagetools inspect docker.io/nemat1976/kallistobustools:v0.0.1
```

## Troubleshooting

### Error: "http2: frame too large" or "connection error"

This means your buildx builder is corrupted. Fix it:
```bash
# Option 1: Use the default builder (recommended)
docker buildx use default

# Option 2: Remove and recreate the custom builder
docker buildx rm multiarch
docker buildx create --name multiarch --driver docker-container --use
docker buildx inspect --bootstrap
```

### Error: "exec format error" when booting buildkit

This happens on ARM Macs with the `docker-container` driver. **Solution**:
```bash
# Remove the problematic custom builder
docker buildx rm multiarch

# Use the default builder instead (it supports multi-arch)
docker buildx use default
docker buildx inspect default  # Verify it shows linux/amd64 and linux/arm64

# Now you can build multi-arch images
docker buildx build --platform linux/amd64,linux/arm64 ...
```

**Why**: The default builder uses the `docker` driver which works correctly on ARM Macs, 
while the `docker-container` driver has architecture compatibility issues.

### Error: "Illegal instruction" when running container

If you still encounter "Illegal instruction" errors:

1. **Verify the image was built correctly for your architecture**:
   ```bash
   docker manifest inspect docker.io/nemat1976/kallistobustools:v0.0.1
   ```
   Check that it lists both `amd64` and `arm64` platforms.

2. **Force platform selection** (if needed):
   - In Nextflow, use `-profile arm` which sets `--platform=linux/amd64`
   - Or add `docker.runOptions = "--platform=linux/amd64"` to your config

3. **Use conda/mamba instead** (most reliable):
   - Use `-profile mamba` or `-profile conda` in Nextflow
   - This installs architecture-specific binaries at runtime

4. **Check binary compatibility**:
   ```bash
   docker run --rm --platform linux/amd64 docker.io/nemat1976/kallistobustools:v0.0.1 \
     file $(which kallisto)
   ```

## Notes

- **Conda/mamba packages are architecture-specific**: When you install via conda/mamba, it automatically downloads the correct binary for your architecture
- **Multi-arch builds**: Docker buildx builds separate images for each architecture, then creates a manifest that points to the correct one
- **Performance**: Native binaries (arm64 on ARM Macs) are faster than emulated (amd64 on ARM Macs)
- **Fallback**: If containers don't work, use `-profile mamba` which is the most reliable option
